# Stage 6 roadmap — from a verified core to a physically anchored tornado model

**Status: R1 implemented; R2 (model side) and R3 (forward operator + the
P1/P2/P5 flips) implemented 2026-12-21; R4 harness committed (runs pending);
the Stage-6 moisture lane was rebuilt 2026-12-22 on repository-native
relations only (no imported saturation/microphysics formulas; addendum in
`lab/unified/STAGE6_REPORT.md`); the matrix-operator and full-function
numerics layer, the lattice matrix, the needle models with their analytic
derivation, the needle–atmosphere coupling preflight and the periodic grid
laboratory landed 2026-12-22 as **Stage 2** (`lab/stage2/`,
`lab/stage2/STAGE2_REPORT.md`) — the R5–R6 milestones now sit on a tested
operator/diagnostic foundation; R5–R6 open.** See `lab/unified/STAGE6_REPORT.md` for the
coupled Moore configuration, the moisture lane and the earned flips, with
the committed protocols
`lab/data/stage6_r2_seed.json` and
`empirical/data/curated/stage6_r3_comparison.json`.
The R1 sounding coupling, the track-anchored radar analysis and the pair
protocol are live in `lab/unified/` with committed protocols and the report
`lab/unified/STAGE6_UNIFIED_REPORT.md`.

Stage 6 turns the co-location of a verified
SI atmospheric solver and an observed tornado corpus (both already in this
repository) into a concrete, milestone-by-milestone coupling program. Every
milestone consumes committed files only, produces a committed JSON protocol
and a test, and has explicit acceptance criteria. Nothing beyond the
statuses above is claimed as done; the reports under `lab/` remain the
record of what is.

## Why the repository is already most of the way there

A physically anchored tornado simulation needs three things, and all three
exist here:

1. **A solver in SI units.** `lab/core/atmospheric_fv.py` evolves
   `(rho, rho*u, rho*E)` with an ideal-gas closure on a
   6000 m × 6000 m × 3000 m Cartesian domain, with gravity and a discretely
   balanced hydrostatic reference state (resting-state RHS norm
   **3.43e-20** in the 12³ well-balanced check), wall lower boundary and
   ambient-reservoir lateral/upper boundaries, and an optional
   Smagorinsky LES branch. Its scheme-level verification is recorded in
   `lab/core/STAGE4_REPORT.md` and the Stage-5 validation reports. What it
   lacks is not numerical credibility but **observed initialization and
   observed targets** — which are now in the same repository.
2. **The observations.** `empirical/` ships the Newcastle–Moore tornado of
   20 May 2013 with everything a coupling study needs:
   - two observed soundings for Norman (OUN 72357, 12 and 18 UTC,
     228 profile rows with `pressure_hpa`, `height_m`, `temperature_c`,
     `dewpoint_c`, `theta_v_k`, `height_agl_m`);
   - one KTLX NEXRAD Level II volume (`20130520_201643`,
     volume start 20:16:43 UTC), with low sweeps 0–1 curated as polar
     arrays of shape **(720, 380)** — velocity, reflectivity, masks,
     per-ray Nyquist velocity, full radar geometry;
   - the SPC whole track (`om=451537`, start 35.284 / −97.628, end
     35.341 / −97.3999, length 13.85 mi, width 1900 yd) and two NCEI
     county segments.
3. **Comparability discipline.** Every model–observation pairing is
   currently flagged `comparable=false` in
   `empirical/data/curated/comparison_manifest.json`, and
   `empirical/data/curated/radar_indicators.csv` already carries the
   `model_value` / `empirical_value` / `physical_comparable` columns.
   Stage 6 converts that flag from a blanket disclaimer into a **per-pair
   protocol**: a pairing flips to `comparable=true` only together with a
   documented forward operator, a common coordinate grid and a committed
   rationale (consistent with `CONTRIBUTING.md`, rule 5).

Stage 5 already demonstrated the mechanism the coupling will rely on: a
pressure-deficit seed drives inward radial motion (−0.054 m/s in the
combined configuration) while a vortex-only seed drives a weak outward
response (+0.0024 m/s) — the separation is documented in
`lab/validation/STAGE5_VALIDATION2_REPORT.md`.

## Milestones

### R1 — Sounding-driven atmospheric reference state

**Status: implemented.** `load_sounding_profile` in `lab/core/atmospheric_fv.py`
realizes the observed background; conduction acts on the anomaly `T - T_bg`
so the resting observed atmosphere is an exact discrete equilibrium (RHS norm
1.6e-20; protocols `lab/data/stage6_unified_invariants.json`,
`stage6_unified_moore.json`; report
`lab/unified/STAGE6_UNIFIED_REPORT.md`). The items below are the original
specification, kept for provenance.

- **Inputs:** `empirical/data/curated/moore_soundings.csv`,
  `empirical/data/curated/moore_sounding_indices.csv`
  (OUN 72357, 2013-05-20, 12 & 18 UTC).
- **Work items:**
  1. Add a reference-profile loader to `lab/core/atmospheric_fv.py` that
     integrates the observed temperature/dewpoint profiles into a
     hydrostatic `p(z)`, `rho(z)` base state (virtual-temperature
     correction), replacing the isothermal default
     (`101325 Pa`, `288.15 K`).
  2. Interpolate onto the model z-grid (62.5 m at 48³) with a documented
     scheme (monotone piecewise cubic on `height_agl_m`).
  3. Keep the well-balanced gravity source term intact so the resting
     state stays discretely stationary on the observed profile.
  4. Add an ensemble-difference mode: run the 12 UTC and 18 UTC profiles
     as two base states and record their divergence.
- **Acceptance:**
  - resting-state RHS ‖·‖∞ ≤ 1e-12 Pa m⁻¹ s⁻² on the interpolated observed
    profile (the isothermal default achieves 3.43e-20; the looser target
    accounts for profile interpolation);
  - committed protocol JSON `lab/data/stage6_r1_reference.json` with both
    profiles and the interpolation residual;
  - unit test in `lab/tests/test_atmospheric_fv.py` covering the loader
    and the balance check.
- **Effort:** S.

### R2 — Observation-anchored vortex seed

**Status: implemented 2026-12-21 (model side and observational half).** The
storm-relative moving frame, the radar-bounded seed and the time-alignment
protocol live in `lab/unified/moving_frame.py`; the committed protocol is
`lab/data/stage6_r2_seed.json` (frame velocity 9.108/2.789 m s⁻¹ east/north
from the SPC timing, offset 1243 s to the KTLX volume, seed scale bounded by
the radar folded peak). The footprint-overlap acceptance metric is measured
by the R3 forward operator into `stage6_r3_comparison.json` (P5 = 355 m
after the 1.2 s protocol run, tolerance 1000 m). The items below are the
original specification, kept for provenance.

- **Inputs:** `ktlx_20130520_201643_low_sweeps.npz`,
  `radar_indicators.csv`, `moore_spc_whole_track.csv`, and the
  pressure-deficit protocol from `lab/validation/run_stage5_validation2.py`.
- **Work items:**
  1. Derive the observed vortex anchor from the radar volume: Doppler
     velocity couplet centroid and near-surface azimuthal-shear footprint
     (sweeps 0–1, fixed angle 0.48°, radar at 35.333 / −97.277,
     altitude 388 m).
  2. Map the φ-seed onto that anchor: geographic origin and orientation
     from the SPC track geometry; `velocity_scale_ms` bounded by the
     radar-derived shear estimates instead of the current 25 m/s default.
  3. Handle the scale mismatch explicitly: the SPC track is 13.85 mi
     (~22.3 km) long, the domain is 6 km wide. Adopt a **moving-frame
     configuration** — the box follows the track, inflow boundary values
     are taken from the R1 base state — and record the frame velocity
     from the SPC track timing.
  4. Time-alignment protocol: reconcile the SPC time labels
     (`time=13:56:00, tz=3`) with the radar volume window
     (20:16:43–20:20:50 UTC) as a documented offset, not a silent choice.
- **Acceptance:** the model near-surface azimuthal-shear footprint
  overlaps the observed footprint on a common grid within a tolerance
  stated in the protocol; `lab/data/stage6_r2_seed.json` records the
  anchor, bounds and frame parameters.
- **Effort:** M.

### R3 — Comparability protocol (the `comparable=false` flip)

**Status: implemented 2026-12-21.** The forward operator
(`lab/unified/forward_operator.py`: beam geometry, radial projection, per-ray
Nyquist folding, common-grid azimuthal shear, the verbatim
`_pair_search` on both sides) flips P1/P2/P5 to `comparable=true` in
`empirical/data/curated/stage6_r3_comparison.json` with written rationales;
P3/P4 stay false for the stated reasons. The CI assertion lives in
`empirical/tests/test_stage6_comparability.py`. The items below are the
original specification, kept for provenance.

- **Inputs:** `empirical/scripts/compare_model.py`,
  `comparison_manifest.json`, `radar_indicators.csv`
  (`model_value`/`empirical_value`/`physical_comparable` columns).
- **Work items:**
  1. Define a minimal set of physically matched diagnostics: near-surface
     azimuthal shear on a common polar grid, vortex-centroid track and
     translation vector, and the R1 thermodynamic environment as profile
     error metrics.
  2. Implement the forward operator in `compare_model.py` (model fields →
     the radar-observable quantities, including the geometric sampling of
     sweeps 0–1) so both sides of each pair live in the same SI quantity
     on the same grid.
  3. Flip the affected pairs to `comparable=true` in
     `comparison_manifest.json` with a written rationale in
     `empirical/REPORT.md` (addendum), per `CONTRIBUTING.md` rule 5.
  4. Add a CI assertion: every `comparable=true` row must reference the
     committed R3 protocol entry.
- **Acceptance:** `empirical/data/curated/stage6_r3_comparison.json` with
  per-pair metrics; all flagged pairs have protocol references; the
  existing tests still pass with the new assertion.
- **Effort:** M.

### R4 — Convergence and sensitivity policy for the coupled case

**Status: harness committed 2026-12-21** (`lab/unified/run_stage6_studies.py`:
grid ladder, dt refinement with a fixed horizon, ±10 % seed ensemble,
Coriolis control, resolution-difference table). The full 48→64→96 ladder runs via
`--full` and stays with the operator; the committed protocol is produced by
the machine that runs it (`lab/data/stage6_r4_sensitivity.json`).

- **Work items:** grid ladder 48³ → 64³ → 96³ on the Moore configuration
  (following the Stage-4 finding that enstrophy differed by 6.85% between
  48³ and 64³); dt refinement; seed-variant ensemble (±10 % on
  `velocity_scale_ms`); an optional Coriolis sensitivity run
  (f ≈ 8.4e-5 s⁻¹ at 35.3° N — small against tornado-scale vorticity but
  relevant for the moving-frame inflow).
- **Acceptance:** a resolution-difference table in `lab/unified/STAGE6_REPORT.md`; committed
  run protocols under `lab/data/`.
- **Effort:** L.

### R5 — Machine-learning lane (surrogates and priors)

- **Inputs:** the wide SPC catalog (73,458 tracks) and curated indicator
  tables; task formulations in [`MACHINE_LEARNING.md`](MACHINE_LEARNING.md)
  (A environment→motion, B radar-field CNN, C physics-informed prior,
  D climate time series).
- **Role in the program:** fast surrogates that pre-screen configurations
  for R2/R4, and priors/first guesses for the moving-frame initial state.
- **Acceptance:** splits stratified by year/event to prevent leakage;
  documented metrics; a pointer entry in `lab/unified/STAGE6_REPORT.md`.
- **Effort:** M–L.

### R6 — Release protocol

- **Work items:** freeze the R1–R4 configurations, finalise
  `lab/unified/STAGE6_REPORT.md`, tag the release, and update `CITATION.cff` /
  the Zenodo deposit so the DOI covers the coupled stage.
- **Effort:** S.

## Asset → milestone map

| Asset (committed path) | Used by |
|---|---|
| `empirical/data/curated/moore_soundings.csv` (+indices) | R1 |
| `empirical/data/curated/ktlx_20130520_201643_low_sweeps.npz` | R2, R3 |
| `empirical/data/curated/radar_indicators.csv` | R2, R3 |
| `empirical/data/curated/moore_spc_whole_track.csv` | R2 |
| `empirical/data/curated/moore_ncei_segments.csv` | R3 |
| `empirical/data/curated/comparison_manifest.json` | R3 |
| `empirical/scripts/compare_model.py` | R3 |
| `lab/core/atmospheric_fv.py` | R1–R4 |
| `lab/validation/run_stage5_validation2.py` (pressure-deficit protocol) | R2 |
| `lab/core/run_stage4_studies.py` (grid-ladder harness) | R4 |
| `docs/MACHINE_LEARNING.md` (tasks A–D) | R5 |

## Out of scope for Stage 6

The following are genuinely separate engineering efforts and are **not**
part of, or a precondition for, the milestones above: microphysics and
latent heating (the repository contains no such formulas), terrain and surface-roughness
models, characteristic non-reflecting boundaries (the Stage-5 acoustic
test found no measurable reflection advantage over the current reservoir
ghosts — revisit only if R4 sensitivity runs demand it), real-time
operation, and any forecast claim. The stage delivers what the current
assets already support: a sounding-initialized, radar-anchored,
verification-ready simulation of the Moore 2013 vortex with per-pair
model–observation comparability.

## Principles

1. **Assets before ambition.** A milestone starts only when its input
   files are already committed (all R1–R5 inputs are, today).
2. **Protocols, not prose.** Every numeric statement about the coupled
   case ships as a committed JSON protocol plus a test.
3. **Comparability is earned per pair.** `comparable=false` is the
   default state; the flip is an audited event, never a rewrite of
   history.
4. **Reports keep their history.** Stage 3–5 reports are not retro-edited;
   Stage-6 results go to `lab/unified/STAGE6_REPORT.md` with dated addenda in the
   touched documents.
