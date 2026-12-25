# lab/ — PHI·GYRE numerical laboratory

The numerical heart of Tornado Lab: one package `lab/`, one continuous flow of
physics — from the pseudo-spectral core and atmospheric branches, through
observation coupling and the lattice matrix, to the needle models, the tornado
constructor and the core-stability laboratory. Every numerical block is a named
block of a single ensemble task in `pipeline.py`; there are no separate
`run_*.py` driver scripts. Methodology of each block: [`docs/overview.md`](docs/overview.md)
and [`docs/`](docs/); full verification report: [`../docs/VERIFICATION.md`](../docs/VERIFICATION.md).

The laboratory combines two ideas from
[`wild8highlander/navier-stokes-b`](https://github.com/wild8highlander/navier-stokes-b):

1. **φ-attractor** — a reduced 3D seed inspired by `PHI_MONOGRAPH_RU/EN`: the
   symmetric quadruplet **13, 13, 21, 21** and the ratio
   **R₁/R₂ = φ = (1 + √5)/2**. It is not the monograph's 2D point-vortex
   trajectory and not an exact reproduction of its configuration.
2. **Phase-Gyre / Bθ** — a pointwise Rodrigues rotation of the velocity around
   the local vorticity axis.

> **Status of the model.** The prototype is not a validated tornado laboratory,
> not a proof of Navier–Stokes regularity and not a forecast of a real tornado.
> Independent checks of the point-vortex part live in `../research/`.

## Quick start

Requires Python 3.10+ and NumPy (`requirements.txt` also lists SciPy). The
browser UI uses no CDN, React or other external UI dependency.

```bash
cd lab
python -m pip install -r requirements.txt
python app.py --host 0.0.0.0 --port 8000     # open http://localhost:8000
```

In the browser: select **Phase-Gyre Bθ**, **Control** or **Pulse**; set `Re`,
angle `θ`, `gain`, grid `16³/24³/32³` and seed; press **Apply and restart**;
run, pause, single-step or export CSV; rotate with the mouse and zoom with the
wheel.

For headless runs use the single pipeline from the **repository root**:

```bash
python -m lab.pipeline                        # all blocks, one process, protocols -> lab/data/
python -m lab.pipeline --list                 # the ensemble task and its blocks
python -m lab.pipeline --only gyre_experiment # one block
python -m lab.pipeline --fast                 # smoke profile -> lab/data/_fast/ (never committed)
python -m lab.pipeline --set unified_moore.steps=120
```

The unified artifact `data/unified_results.json` records status, runtime and
headline metrics of all blocks together. With `--only`, missing inputs are
taken from the committed protocols in `data/`.

## What is computed

### Spectral core (`solver.py`)

On the periodic box `[0, 2π]³` the incompressible Navier–Stokes system is
solved:

```text
∂u/∂t + (u·∇)u = −∇p + νΔu + Coriolis,
div u = 0,       ν = 1/Re.
```

Projection uses the rotational form `P[(u·∇)u] = P[u × ω]`, `ω = curl u`.
Numerics: pseudo-spectral FFT representation; grids `8³`, `16³`, `24³`, `32³`;
2/3 dealiasing; Leray projection after nonlinear operations; Heun (RK2)
integration with default `dt = 0.025`; optional Coriolis term `f = 1/Ro`.

### Phase-Gyre control

With the local axis `n = ω/|ω|` and transverse velocity `u⊥`:

```text
Bθ[u] = u + sin(θ_eff) (n × u⊥) - (1 - cos(θ_eff)) u⊥,
n = ω / sqrt(|ω|² + δ²),
θ_eff = θ · gain · gate · |ω| / sqrt(|ω|² + δ²).
```

A second Leray projection follows the rotation. The laboratory records the
energy change at the kick, at the projection and their sum, so the control cost
is visible. Pulse mode uses the Phase-Gyre window `t ∈ [0.75, 2.15]`.

Metrics: `energy = 0.5⟨|u|²⟩`, `enstrophy = 0.5⟨|ω|²⟩`, `vorticity_max`,
`bkm_integral` (trapezoidal `∫‖ω‖∞ dt`), `dissipation`, `divergence_max`, and
`gyre_cumulative_energy_delta`. Tracers are a visualization layer only, carried
by the same velocity field with periodic trilinear interpolation.

### Atmospheric branches

| Branch | Module | What it solves | UI selector |
|---|---|---|---|
| Incompressible NS + gyre | `solver.py` | Periodic pseudo-spectral NS with φ-seed and Bθ control | `ns` |
| Boussinesq + LES | `boussinesq.py` | Incompressible velocity coupled to scalar buoyancy; optional constant-Cs Smagorinsky LES | `boussinesq` |
| Compressible | `compressible.py` | Conservative ideal-gas DNS/LES with resolution and time-step studies | `compressible` |
| SI finite volume | `atmospheric_fv.py` | Conservative finite-volume prototype in SI units, observed-sounding initialization, Coriolis, well-balanced hydrostatics | `atmospheric_fv` |

Boussinesq uses a constant reference density; it is not variable-density
Navier–Stokes. The Smagorinsky closure is an optional frozen-coefficient SGS
model, not dynamic LES, RANS or an empirically calibrated model. The
compressible branch is a conservative ideal-gas prototype, not a
variable-thermodynamics atmospheric model. The SI branch is a prototype with a
documented sub-grid boundary for needles.

### Observation coupling

`sounding.py`, `moisture.py`, `moving_frame.py`, `radar_reference.py`,
`forward_operator.py` and `radial_fit.py` connect the model to the curated
Moore 2013 records under `../empirical/data/curated/`: observed OUN profiles,
the moist equilibrium, the storm-relative track frame, the KTLX radar volume
and the Doppler radial-profile fit. Comparability flags flip to `true` only
when a forward operator and a written rationale exist.

## The single ensemble task

`pipeline.py` runs one task `ensemble` that executes every block in physics
order: radar pairs → R2/R3/R4/needles, the R2 snapshot → 2.1, the 2.8 protocol
→ 2.10.

| Group | Block | Section | Output in `data/` |
|---|---|---|---|
| Core | `gyre_experiment` | spectral core | `experiment.{json,csv}`, `experiment_baseline.csv` |
| Validation | `atmospheric_studies` | SI branch reference fields | `stage4_studies.json`, `stage4_atmospheric_64_fields.npz` |
| Validation | `validation1` | acoustic, Couette, radial seed | `stage5_validation.json` |
| Validation | `validation2` | acoustic sweep, moving lid, radial controls | `stage5_validation2*.json`, `acoustic_n*.json`, `couette_n*.json` |
| Validation | `dynamics_studies` | boundaries, ghost check, 48³ smoke | `stage5_studies.json`, `stage5_atmospheric_48_fields.npz` |
| Branches | `boussinesq_studies` | Boussinesq grid/dt sensitivity | `boussinesq_sensitivity.json`, CSVs, `boussinesq_reference_fields.npz` |
| Branches | `compressible_studies` | compressible DNS/LES + sensitivity | `compressible_stage3_studies.json`, CSVs, fields NPZ |
| Branches | `les_studies` | LES on/off and grid/dt sensitivity | `les_studies.json`, CSVs, `les_fields.npz` |
| Coupling | `unified_moore` | R1: invariants, Moore case, radar pairs | `stage6_unified_invariants.json`, `stage6_unified_moore*.json`, NPZs, `stage6_unified_radar_pairs.json` |
| Coupling | `r2_r3` | R2+R3: moving frame, moist run, forward flips | `stage6_r2_seed.json`, `stage6_r2_moore_moist_fields.npz`, `../empirical/data/curated/stage6_r3_comparison.json` |
| Coupling | `radial_fit` | Doppler profile fit, Δp, R_funnel, EF catalog | `stage12_radial_fit.json` |
| Coupling | `r4_harness` | R4: grid ladder, dt, seed ensemble, Coriolis | `stage6_r4_sensitivity.json`, `stage6_r4_cache/` |
| Numerics | `full_functions` | 2.1 full derived functions | `stage7_full_functions.{json,npz}` |
| Lattice | `lattice` | 2.2 lattice matrix | `stage8_lattice.json` |
| Needles | `needle_ensemble` | 2.3a mixed-needle ensemble | `stage8_needle_ensemble.json` |
| Needles | `needles` | 2.3b antenna lattice + aperture ladder | `stage9_needles.{json,npz}`, `stage9_needle_ladder.{json,npz}` |
| Needles | `needle_derivation` | 2.3c analytic derivation | `stage9_needle_derivation.{json,npz}` |
| Needles | `needle_coupling` | 2.4 atmospheric coupling | `stage9_atmospheric_needle_comparison.json` |
| Needles | `pi_needles` | 2.7 Π-needle certificate | `stage9_pi_antenna.json` |
| Lattice | `grid_lab` | 2.5 discretization laboratory | `stage10_benchmark.json` |
| Core | `tornado_state` | 2.6 tornado constructor | `stage11_tornado_state.json` |
| Core | `vortex_core` | 2.8 core stability + damping sweep | `stage11_vortex_core{,_sweep}.json` |
| Lattice | `lattice_eigen` | 2.10 lattice eigenproblem | `stage2_lattice_eigen.json` |

Historical committed records that no block rewrites: `stage9_preflight.json`
(2.4 preflight), `master_equation_assembly.json` (master-equation assembly by
`python -m lab.master_equation`). `data/README.md` gives the full file map.

## HTTP API (`app.py`)

`/api/reset` accepts the physics branch:

```json
{ "branch": "atmospheric_fv", "config": { "grid": 24, "rotation": true,
  "coriolis_f_s1": 8.43e-5, "sounding_csv": "empirical/data/curated/moore_soundings.csv",
  "sounding_utc": "2013-05-20T12:00:00Z" } }
```

| Method | Path | Purpose |
|---|---|---|
| GET | `/api/health` | Health check |
| GET | `/api/state` | Configuration, metrics, history, field and tracers |
| POST | `/api/reset` | Reset with a JSON configuration / branch |
| POST | `/api/step` | `{ "steps": 1 }` — advance steps |
| POST | `/api/run` | Reset + batched run |
| GET | `/api/export.csv` | Metric history |
| GET | `/api/export.json` | Saved history and configuration |

Example:

```bash
curl -X POST http://localhost:8000/api/step \
  -H 'Content-Type: application/json' -d '{"steps": 10}'
```

## Module map

**Core and branches**
- `solver.py` — pseudo-spectral NS core, φ seed, Bθ control, diagnostics.
- `boussinesq.py` — dimensionless velocity/buoyancy branch + Smagorinsky LES.
- `compressible.py` — conservative ideal-gas branch, DNS/LES studies.
- `atmospheric_fv.py` — SI finite-volume branch: sounding, Coriolis, well-balanced.
- `master_equation.py` — assembles all formulas of the ensemble task into one evolution operator and metric set (`python -m lab.master_equation`).
- `two_cylinder.py` — two-cylinder corkscrew deepening: the lateral cylinder axis wound as a conical helix around the trunk, one closed dynamical principle (field–axes–cores–phase–envelope), letters 𝓣₂/𝓦/𝓚/𝓗 of the master equation, 17 identities at machine precision (`python -m lab.two_cylinder`).

**Observation coupling**
- `sounding.py` — observed sounding profile loading.
- `moisture.py` — moist branch and observed moist background.
- `moving_frame.py` — storm-relative frame, study-track timing, radar-bounded seed.
- `radar_reference.py` — KTLX volume access, tracks and radar reference quantities.
- `forward_operator.py` — radar forward operator and comparability protocol.
- `radial_fit.py` — generalized radial profile fit, cyclostrophic Δp, R_funnel, EF comparison.

**Extension layer 2.1–2.11**
- `operators.py` — sparse gradient/divergence/Laplacian, Poisson solve, streamfunction (2.1).
- `full_functions.py` — vorticity budget, pressure perturbation, helicity, SRH, indices (2.1).
- `lattice.py` — semi-discrete lattice Jacobian `A(q)` (2.2).
- `needle_model.py` — reduced-order mixed-needle ensemble (2.3a).
- `needles.py` — needle antenna lattice and aperture ladder (2.3b).
- `needle_derivation.py` — analytic derivation and inevitability audit (2.3c).
- `needle_coupling.py` — divergence-free needle perturbation in the FV branch (2.4).
- `vortex_grid_lab.py` — FD2/FD4/Fourier discretization laboratory (2.5).
- `tornado_state.py` — balanced tornado constructor on the lattice (2.6).
- `pi_needles.py` — Π-needle stabilizer certificate (2.7).
- `vortex_core_stability.py` — vortex-core stability laboratory (2.8).
- `lattice_eigen.py` — linearized-Euler eigenproblem on the lattice (2.10).

**Entry points and assets**
- `pipeline.py` — the single `ensemble` task and its blocks.
- `app.py` — zero-framework HTTP server over four branches.
- `static/` — zero-dependency UI (`index.html`, `styles.css`, `app.js`); see [`static/README.md`](static/README.md).
- `docs/` — per-block methodology; see [`docs/README.md`](docs/README.md) and [`docs/overview.md`](docs/overview.md).
- `data/` — committed protocols and reference fields; see [`data/README.md`](data/README.md).
- `tests/` — the lab test suite; see [`tests/README.md`](tests/README.md).
- `requirements.txt` — NumPy and SciPy.

## Tests

```bash
cd lab
PYTHONPATH=. python -m pytest tests -q     # 215 tests
```

The suite covers the golden ratio, initial-field and projection divergence, RK2
step finiteness, the gyre-kick measurement and CSV export, plus every extension
block (operators, full functions, lattice, needles, derivation, coupling, grid
lab, tornado constructor, Π-needles, core stability, lattice eigenproblem,
master equation).

## Limitations

This is a compact research prototype, not a validated tornado DNS:

- the φ-seed is a reduced 3D parameterization, not a solution of the
  monograph's equations; short runs and divergence diagnostics are not DNS
  validation of a tornado;
- periodic boxes replace the real atmosphere in the spectral/Boussinesq/
  compressible branches;
- no terrain, clouds or boundary layers in the periodic branches;
- resolution is small; fine vortex structure is unresolved;
- the Phase-Gyre is a separate geometric control operator, not derived from
  Navier–Stokes;
- projection after rotation can change energy; this is measured explicitly;
- results are not evidence of global regularity and not a real-tornado forecast.

Temporal stability or small `div(u)` is not proof of spatial convergence or
physical validation. See `../docs/MODEL_SCOPE.md` and
`../docs/VERIFICATION.md` for the exact boundaries.
