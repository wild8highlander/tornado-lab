# Stage 6 report — R2 moving frame, repository-native moisture lane,
# R3 forward operator, R4 sensitivity harness

**Date:** 2026-12-22 · **Status:** R2 model side, R3 flips (P1/P2/P5) and the
R4 harness implemented and committed. This report documents the work that
turns the verified SI core into a physically anchored Moore-2013 tornado
configuration.

**Scope rule (binding for this stage).** Every relation used is either
(a) already present in the repository at commit `96790cf` — the ideal-gas law
`p = rho R T`, the hydrostatic balance `dp/dz = -rho g`, the Rusanov face
flux, the viscous/Fourier closures of `lab/core/atmospheric_fv.py`, the buoyancy
variable of `lab/core/boussinesq.py`, the beam geometry of
`empirical/scripts/prepare_moore_sample.py` — or (b) an algebraic identity
applied to columns committed in
`empirical/data/curated/moore_soundings.csv` (pressure, height, temperature,
dewpoint, relative humidity, mixing ratio, wind, theta, theta-e, theta-v).

No formula is imported from the thermodynamics or microphysics literature.
The repository contains no saturation-vapour-pressure formula, no latent-heat
coefficient and no rain-drop constants, so phase changes are **not**
computed.  What the committed data does support is a genuine moist
background and a transported vapour tracer, and that is what this stage
implements.  Importing a Bolton/Kessler closure would make the result someone
else's calculation rather than this repository's own.

Every number below is produced by the committed scripts
(`lab/unified/run_stage6_r2_r3.py`, `lab/unified/run_stage6_studies.py`) and stored in
the committed protocols (`lab/data/stage6_r2_seed.json`,
`empirical/data/curated/stage6_r3_comparison.json`); nothing is copied from a
previous run.

Predecessor report: `lab/unified/STAGE6_UNIFIED_REPORT.md` (R1 + the
observational halves of R2/R3). Roadmap context: `docs/ROADMAP.md`.

## 1. What was implemented

| Item | Where | What changed |
|---|---|---|
| R2: storm-relative moving frame | `lab/unified/moving_frame.py` | Tornado duration (2340 s) and survey translation speed (9.525 m s⁻¹ SPC length, 9.261 m s⁻¹ flat-metric geometry) are derived from the committed SPC/NCEI records; the documented time alignment (tornado start 19:56:00Z vs KTLX volume start 20:16:43Z → offset 1243 s, track fraction 0.5312) replaces the previous silent choice. Frame velocity (east 9.108, north 2.789 m s⁻¹, bearing 72.974°) drives the storm-relative environment wind: the observed OUN 72357 profile minus the frame velocity fills `q_ambient`, so the linearized characteristic lateral boundaries feed the observed base-state wind — the ROADMAP R2 "inflow from the R1 base state" mechanism. |
| R2: radar-anchored seed | `lab/unified/moving_frame.py::build_seed_config` | The φ-seed is rotated rigidly into the track frame (exact periodic resampling + vector-component rotation), flipped to the cyclonic sense, and its `velocity_scale_ms` is bounded by the radar couplet's folded peak speed (25 m s⁻¹). The frame origin is the observed couplet midpoint, so the P5 overlap metric measures the model's ability to *hold* the observed anchor rather than a seeded identity. |
| Moisture (native) | `lab/unified/moisture.py` | `MoistAtmosphericFiniteVolume` extends the untouched dry core with three committed-data relations: (a) vapour `r_v(z)` is the committed `mixing_ratio_g_kg` column, transported as the conservative tracer `rho r_v` with the same first-order upwind face fluxes the momentum equation uses; (b) the saturation diagnostic is the data identity `r_vs = r_v / RH` from the committed `rh_percent` column; (c) the moist background uses the committed `theta_k` / `theta_v_k` columns through `T_v = T · theta_v / theta`, and the density follows from the repository's own ideal-gas law `rho = p / (R_d T_v)`. The well-balanced gravity correction is recomputed on `rho`, so the resting observed moist atmosphere is an exact discrete equilibrium (RHS norm < 1e-12, tested). No condensation, no latent heat, no rain. |
| R3: forward operator | `lab/unified/forward_operator.py` | Model SI fields → radar observables: 4/3-earth beam geometry (the same formula as `prepare_moore_sample.beam_height_m`), radial projection `v_r = u sin(az) cos(el) + v cos(az) cos(el) + w sin(el)`, per-ray Nyquist folding `((v+V_n) mod 2V_n) − V_n` with the committed per-ray `V_n`, and the identical central-difference azimuthal-shear stencil applied to both sides on the common (720, 380) polar grid. The track-anchored couplet search reuses `radar_reference._pair_search` verbatim on the forward-operated field. |
| R3: comparability flips | `empirical/data/curated/stage6_r3_comparison.json`, `comparison_manifest.json` | P1/P2/P5 flip to `comparable=true` with a documented forward operator and written rationale; P3/P4 stay false (imposed frame velocity would make the comparison circular; no damage forward model exists). The CI assertion (`empirical/tests/test_stage6_comparability.py`) enforces that every `comparable=true` row references the committed protocol. `compare_model.py` preserves the Stage-6 block when it regenerates the manifest. |
| R4: sensitivity harness | `lab/unified/run_stage6_studies.py` | Grid ladder (default 24→32, `--full` for the ROADMAP 48→64→96), dt refinement with a fixed physical horizon, ±10 % seed ensemble, Coriolis control; a resolution-difference table (raw relative differences of the repository's own diagnostics, no convergence index) with explicit "not a convergence proof" wording; per-run caching under `data/stage6_r4_cache/`. |
| Unified API + UI | `lab/app.py`, `lab/static/` | The atmospheric branch accepts the moisture/frame keys and serves the moist class; `/api/preset/moore` exposes the R2 coupled configuration from the committed records; the browser UI became branch-aware (per-branch controls, SI readout block, slice selector ωz/`|u|`/w/q_v, Moore-2013 preset button). The SI-branch charts now draw real curves (shared-invariant aliases are injected into the whole history, not just the last record). |

## 2. The coupled Moore configuration (committed protocol)

`lab/data/stage6_r2_seed.json` — one configuration, every parameter from a
committed file:

| Parameter | Value | Source |
|---|---:|---|
| Tornado duration | 2340 s | SPC start 19:56:00Z / NCEI end 20:35:00Z |
| Survey translation speed | 9.525 m s⁻¹ (SPC length), 9.261 m s⁻¹ (geometry) | SPC `len` = 13.85 mi over the record duration |
| Track bearing | 72.974° | flat local metric at the mean track latitude |
| Frame velocity (east, north) | (9.108, 2.789) m s⁻¹ | speed × bearing |
| Time alignment | tornado → volume start = 1243 s (fraction 0.5312) | SPC label tz=3 = CST reconciled in the curated file |
| Storm-relative surface wind | u = −10.339, v = +0.594 m s⁻¹ | OUN 12 UTC profile minus frame velocity |
| Seed velocity scale | 25.0 m s⁻¹ (= radar folded peak, bounded) | `stage6_unified_radar_pairs.json` |
| Coriolis f | 8.4302e-5 s⁻¹ | `moore_coriolis_f_s1()` at 35.3125° N |
| Background state | observed OUN 72357, 12 UTC | R1 loader |
| Vapour | r_v(z) = committed `mixing_ratio_g_kg` | surface 15.11 g kg⁻¹ observed, 15.05 g kg⁻¹ carried at t = 1.21 s |
| Saturation diagnostic | r_vs(z) = r_v(z) / RH(z) | committed `rh_percent` column |
| Virtual temperature | T_v(z) = T(z) · theta_v(z) / theta(z) | committed `theta_k`, `theta_v_k` columns |
| Moist density | rho(z) = p(z) / (R_d T_v(z)) | repository ideal-gas law |

Coupled run: 24³ grid (250 m spacing), 24 RK2 steps at dt ≈ 0.0508 s
(final t = 1.21 s), LES on, moisture + storm-relative wind on, wall time
1.1 s:

| Quantity (SI) | Value |
|---|---:|
| Peak wind speed | 48.96 m s⁻¹ |
| Peak vorticity | 0.176 s⁻¹ |
| Enstrophy | 5.606e-4 s⁻² |
| Mean radial velocity | +0.289 m s⁻¹ (initial outward adjustment) |
| Surface mixing ratio | 15.05 g kg⁻¹ (observed column 15.11) |
| Surface relative humidity | 89.9 % |
| Column water vapour | 21.60 kg m⁻² |
| Saturation ratio (max) | 0.981 (no phase change computed) |
| Virtual temperature at the surface | 297.07 K (dry T = 294.9 K) |
| Temperature-anomaly RMS | 0.374 K |
| SGS dissipation | 3.60e-2 W m⁻³ |

The dry default (all moisture keys unset) remains bit-for-bit identical to
`AtmosphericFiniteVolume`; `test_dry_default_matches_parent_bit_for_bit` pins
this.

## 3. Forward-operator comparison (the earned flips)

`empirical/data/curated/stage6_r3_comparison.json` — both sides of each pair
are now the same SI quantity on the same grid:

| Pair | Observed | Model (forward-operated) | Comparable |
|---|---:|---:|---|
| P1 track-anchored couplet shear (s⁻¹) | 0.4331 | 0.4754 | **true** — same `_pair_search` operator on both sides |
| P1 common-grid peak azimuthal shear (s⁻¹) | 0.2299 | 0.2452 | **true** — identical stencil on the (720, 380) grid |
| P2 peak folded gate speed (m s⁻¹) | 26.0 | 26.091 | **true** — beam projection + per-ray Nyquist folding |
| P5 shear-footprint centroid offset from the observed anchor (m) | 0 (origin) | 354.8 | **true** — tolerance 1000 m (= max(1000, 4·Δx)), inside |
| P3 translation speed | — | — | **false** — the frame velocity is an imposed configuration parameter; the comparison would be circular |
| P4 core width | — | — | **false** — damage-survey width ≠ velocity core radius; no damage forward model |

The P1/P2 agreement at this horizon is partly by construction — the seed
scale is bounded by the radar couplet — so the honest reading is: the forward
operator reproduces the observed sampling of a vortex seeded at the radar
anchor, and the run *holds* the anchor (P5 = 355 m drift after 1.2 s). The
quantities become physically meaningful comparisons as the run horizon and
grid grow (R4); nothing here is claimed as tornado validation.

## 4. R4 harness (code committed, full ladder pending)

`lab/unified/run_stage6_studies.py` is the deliverable; the heavy runs stay with the
operator. Defaults produce the committed `stage6_r4_sensitivity.json` from
the modest ladder; `--full` runs the ROADMAP ladder:

```bash
cd lab
python run_stage6_studies.py --ladder 24,32 --steps 12   # committed default
python run_stage6_studies.py --full                      # 48, 64, 96 (hours)
```

The resolution table reports the raw relative difference
`(f_coarse - f_fine) / f_fine` between successive ladder pairs. No
grid-convergence index, formal order or safety factor is assumed; monotonicity
across the full ladder is required before any convergence statement, exactly
as in the Stage-4/5 studies.

## 5. Validation performed

- **Dry parity.** `MoistAtmosphericFiniteVolume` with all moisture keys unset
  reproduces the parent initial state and ambient state bit-for-bit.
- **Moist resting equilibrium.** With the observed moist background, the RHS
  of the resting state is below 1e-12 in every component (the well-balanced
  correction is recomputed on the virtual-temperature density).
- **Committed-column identities.** `r_vs = r_v / RH` round-trips the
  committed relative humidity to 1e-12; `T_v / T = theta_v / theta` holds to
  1e-12 on the committed profile.
- **Vapour conservation.** On a periodic closed domain the tracer sum is
  conserved to 1e-12 relative over three steps.
- **Short run.** The coupled run stays finite and physical (positive vapour,
  positive column water, finite peak speed and vorticity).
- **Forward operator.** P1/P2/P5 flip to comparable with the numbers above;
  the CI test enforces the protocol reference.

## 6. What is deliberately not computed, and why

| Process | Why it is absent |
|---|---|
| Saturation vapour pressure | the repository has no `e_s(T)` formula; the observed saturation state enters only through the committed `rh_percent` identity |
| Condensation / latent heating | no latent-heat coefficient `L_v` exists in the repository; a moist-adiabat cannot be assembled from its equations |
| Rain / sedimentation | no drop-size or fall-speed relation exists in the repository |
| CAPE / CIN parcel ascent | no moist-adiabat or LCL formula exists; the committed reported MUCAPE/MUCIN are used as the observational index instead |
| Ice processes | out of scope of the committed data (domain top 3 km, profile above 0 °C) |

These are scope statements, not failures: each process would require a
formula from outside the repository, and the stage's contract is to use only
the repository's own formulas and committed data.

## 7. Reproduction

```bash
cd /home/z/my-project/repo-tornado
python lab/unified/run_stage6_r2_r3.py --grid 24 --steps 24
python lab/stage2/run_full_functions.py
cd lab && python run_stage6_studies.py --ladder 24,32 --steps 12
```

Tests: `cd lab && python -m pytest tests -q` (112 passed at the time of
writing), plus `cd empirical && python -m pytest tests -q` (13 passed).
