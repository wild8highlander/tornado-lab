# Stage 6 report — R2 moving frame, max-physics moisture lane, R3 forward
# operator, R4 convergence harness

**Date:** 2026-12-21 · **Status:** R2 model side, R3 flips (P1/P2/P5) and the
R4 harness implemented and committed. This report documents the work that
turns the verified SI core into a physically anchored Moore-2013 tornado
configuration, executed strictly with the formulas, operators and committed
data of this repository. Every number below is produced by the committed
scripts (`lab/unified/run_stage6_r2_r3.py`, `lab/run_stage6_studies.py`) and
stored in the committed protocols (`lab/data/stage6_r2_seed.json`,
`empirical/data/curated/stage6_r3_comparison.json`); nothing is copied from a
previous run.

Predecessor report: `lab/unified/STAGE6_UNIFIED_REPORT.md` (R1 + the
observational halves of R2/R3). Roadmap context: `docs/ROADMAP.md`.

## 1. What was implemented

| Item | Where | What changed |
|---|---|---|
| R2: storm-relative moving frame | `lab/unified/moving_frame.py` | Tornado duration (39 min) and survey translation speed (9.525 m s⁻¹ SPC length, 9.261 m s⁻¹ flat-metric geometry) are derived from the committed SPC/NCEI records; the documented time alignment (tornado start 19:56:00Z vs KTLX volume start 20:16:43Z → offset 1243 s, track fraction 0.5312) replaces the previous silent choice. Frame velocity (east 9.108, north 2.789 m s⁻¹, bearing 72.974°) drives the storm-relative environment wind: the observed OUN 72357 profile minus the frame velocity fills `q_ambient`, so the linearized characteristic lateral boundaries feed the observed base-state wind — exactly the ROADMAP R2 "inflow from the R1 base state" mechanism. |
| R2: radar-anchored seed | `lab/unified/moving_frame.py::build_seed_config` | The φ-seed is rotated rigidly into the track frame (exact periodic resampling + vector-component rotation), flipped to the cyclonic sense, and its `velocity_scale_ms` is bounded by the radar couplet's folded peak speed (25 m s⁻¹) instead of an arbitrary default. The frame origin is the observed couplet midpoint, so the P5 overlap metric measures the model's ability to *hold* the observed anchor rather than a seeded identity. |
| Max-physics: moisture | `lab/unified/moisture.py` | `MoistAtmosphericFiniteVolume` extends the untouched dry core with (a) vapour from the observed dewpoint via Bolton/Tetens `e_s(T) = 611.2 exp(17.67 (T−273.15)/(T−29.65))`, `r_v = ε e/(p−e)`; (b) moist-air buoyancy through the virtual-density factor `β = (1+r_v+r_c)/(1+r_v/ε)` applied to the gravity source, with the well-balanced correction recomputed at the same `β` so the resting moist observed atmosphere stays an exact discrete equilibrium (RHS norm 2.3e-20); (c) a Kessler-style warm saturation adjustment with `L_v(T) = (2500.8 − 2.36 (T−273.15))·1e3` J kg⁻¹, operator-split once per RK2 step, conserving total water exactly; (d) conservative first-order upwind transport of `(ρ r_v, ρ r_c)` with the same face velocities the momentum fluxes use. |
| R3: forward operator | `lab/unified/forward_operator.py` | Model SI fields → radar observables: 4/3-earth beam geometry, radial projection `v_r = u sin(az) cos(el) + v cos(az) cos(el) + w sin(el)`, per-ray Nyquist folding `((v+V_n) mod 2V_n) − V_n`, and the identical central-difference azimuthal-shear stencil applied to both sides on the common (720, 380) polar grid. The track-anchored couplet search reuses `radar_reference._pair_search` verbatim on the forward-operated field. |
| R3: comparability flips | `empirical/data/curated/stage6_r3_comparison.json`, `comparison_manifest.json` | P1/P2/P5 flip to `comparable=true` with a documented forward operator and written rationale; P3/P4 stay false (imposed frame velocity would make the comparison circular; no damage forward model exists). The CI assertion (`empirical/tests/test_stage6_comparability.py`) enforces that every `comparable=true` row references the committed protocol. `compare_model.py` preserves the Stage-6 block when it regenerates the manifest. |
| R4: convergence harness | `lab/run_stage6_studies.py` | Grid ladder (default 24→32, `--full` for the ROADMAP 48→64→96), dt refinement with a fixed physical horizon, ±10 % seed ensemble, Coriolis control; a GCI-style table (Roache, formal p = 2, Fs = 1.25) with explicit "not a convergence proof" wording; per-run caching under `data/stage6_r4_cache/`. |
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
| Moisture | r_v(z) from the observed dewpoint | surface 15.13 g kg⁻¹ derived vs 15.11 g kg⁻¹ observed column (cross-check) |

Coupled run: 24³ grid (250 m spacing), 24 RK2 steps at dt ≈ 0.0508 s
(final t = 1.21 s), LES on, moisture + condensation + storm-relative wind on,
wall time 1.1 s:

| Quantity (SI) | Value |
|---|---:|
| Peak wind speed | 48.99 m s⁻¹ |
| Peak vorticity | 0.176 s⁻¹ |
| Enstrophy | 5.604e-4 s⁻² |
| Mean radial velocity | +0.291 m s⁻¹ (initial outward adjustment) |
| Surface mixing ratio | 15.05 g kg⁻¹ (initial 15.13) |
| Column water vapour | 21.8 mm |
| Peak condensate | 2.65 g kg⁻¹ (condensed 0.0071 kg m⁻²) |
| Virtual-density factor β | 0.9900 – 0.9983 |
| Temperature-anomaly RMS | 0.376 K |
| SGS dissipation | 3.62e-2 W m⁻³ |

## 3. Forward-operator comparison (the earned flips)

`empirical/data/curated/stage6_r3_comparison.json` — both sides of each pair
are now the same SI quantity on the same grid:

| Pair | Observed | Model (forward-operated) | Comparable |
|---|---:|---:|---|
| P1 track-anchored couplet shear (s⁻¹) | 0.4331 | 0.4752 | **true** — same `_pair_search` operator on both sides |
| P1 common-grid peak azimuthal shear (s⁻¹) | 0.2299 | 0.2452 | **true** — identical stencil on the (720, 380) grid |
| P2 peak folded gate speed (m s⁻¹) | 26.0 | 26.089 | **true** — beam projection + per-ray Nyquist folding |
| P5 shear-footprint centroid offset from the observed anchor (m) | 0 (origin) | 355.0 | **true** — tolerance 1000 m (= max(1000, 4·Δx)), inside |
| P3 translation speed | — | — | **false** — the frame velocity is an imposed configuration parameter; the comparison would be circular |
| P4 core width | — | — | **false** — damage-survey width ≠ velocity core radius; no damage forward model |

The P1/P2 agreement at this horizon is partly by construction — the seed
scale is bounded by the radar couplet — so the honest reading is: the forward
operator reproduces the observed sampling of a vortex seeded at the radar
anchor, and the run *holds* the anchor (P5 = 355 m drift after 1.2 s). The
quantities become physically meaningful comparisons as the run horizon and
grid grow (R4); nothing here is claimed as tornado validation.

## 4. R4 harness (code committed, full ladder pending)

`lab/run_stage6_studies.py` is the deliverable; the heavy runs stay with the
operator. Defaults produce the committed `stage6_r4_sensitivity.json` from
the modest ladder; `--full` runs the ROADMAP ladder:

```bash
cd lab
python run_stage6_studies.py --ladder 24,32 --steps 12   # committed default
python run_stage6_studies.py --full                      # 48, 64, 96 (hours)
```

The GCI table assumes formal order p = 2 and Fs = 1.25 between successive
ladder pairs; monotonicity across the full ladder is required before any
convergence statement, exactly as in the Stage-4/5 studies.

## 5. Test coverage

`lab/tests/test_moist.py` (13 tests), `lab/tests/test_moving_frame.py` (9),
`lab/tests/test_forward_operator.py` (9) and
`empirical/tests/test_stage6_comparability.py` (4) cover every new item: the
dry-parent bit-for-bit parity, the exact discrete equilibrium of the moist
observed background (RHS norm < 1e-12), the dewpoint-to-mixing-ratio
cross-check against the observed column, exact total-water conservation of
the adjustment and of closed-domain tracer transport, the latent-heating rate
law (heating/cooling signs), the virtual-density factor limits, the wind
direction convention and the storm-relative transformation, the track timing
and time-alignment values recomputed from the committed CSVs, the beam-height
model, the radial-projection sign convention, Nyquist folding, the
common-grid shear stencil, trilinear sampling with out-of-domain masking, the
forward operator on a synthetic along-track flow, the pair flags and the CI
protocol-reference assertion. Full repository matrix after this stage:
**lab 93 tests green** (63 → 93), **empirical 13 green** (9 → 13).

## 6. What this is, and what it is not

This is a sounding-initialized, radar-anchored, storm-relative, moist
configuration of the verified SI finite-volume core, with a per-pair
model–observation protocol in which the comparability flags are earned by a
documented forward operator. It is **not** a validated tornado simulation and
this report does not claim one:

- the moisture lane is a warm-cloud bulk saturation adjustment — no ice
  phase, no sedimentation, no rain evaporation; vapour mass enters buoyancy
  through the virtual-density factor, not the dynamic density; the latent
  heating uses the dry-core density as its mass basis (O(q) error);
- the saturation adjustment and the tracer transport are first-order
  operator-split schemes; the coupled run horizon (1.2 s) is an adjustment
  transient, not a tornado life cycle;
- P3/P4 remain `comparable=false` for principled reasons, and the flipped
  P1/P2 values inherit the seed's radar-anchored construction;
- terrain, surface roughness, radiation and non-reflecting boundaries remain
  open (ROADMAP out-of-scope list and Stage-5 findings stand).

## 7. Reproduce

```bash
cd lab
PYTHONPATH=. python -m pytest tests -q                          # 93 tests
python unified/run_stage6_r2_r3.py --grid 24 --steps 24         # R2+R3 protocols
python run_stage6_studies.py --ladder 24,32 --steps 12          # R4 default study
python app.py --branch atmospheric_fv --port 8000               # UI, Moore preset button
```

Protocols: `lab/data/stage6_r2_seed.json`,
`lab/data/stage6_r2_moore_moist_fields.npz`,
`empirical/data/curated/stage6_r3_comparison.json`, and the updated
`empirical/data/curated/comparison_manifest.json` (`stage6_coupled_pairs`
block). The R4 protocol (`lab/data/stage6_r4_sensitivity.json`) is produced
by the operator on the machine that runs the ladder.
