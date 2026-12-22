# Stage 6 unified laboratory report

**Date:** 2026-12-21 · **Status:** implemented and committed. This report
documents the Stage-6 unification of the laboratory into one SI physical
structure, executed strictly with the formulas, constants, operators and data
that already exist in this repository. Every number below is produced by the
committed scripts and stored in the committed protocols under `lab/data/`;
nothing is copied from a previous run.

Source plan: the four unification items (A) split thermal conductivity,
(B) Coriolis, (C) unified vortex diagnostics, (D) observed-sounding coupling —
plus the four-branch HTTP API. Roadmap context: `docs/ROADMAP.md`.

## 1. What was implemented

| Item | Where | What changed |
|---|---|---|
| A. Split conductivity | `lab/core/atmospheric_fv.py::split_conductivity` | `kappa = (mu_mol/Pr + mu_t/Pr_t) * cp` with `cp = cv + R`, the same closure as `lab/core/compressible.py`. The pre-Stage-6 behaviour (molecular Pr applied to the total viscosity) is recovered exactly at `mu_t = 0`, so every DNS regression is unchanged. |
| B. Coriolis | `lab/core/atmospheric_fv.py` RHS | Optional `rotation=True` adds `-f (z_hat x rho*u)` to the two horizontal momentum equations, matching `lab/core/solver.py`'s `(f*v, -f*u, 0)`. A rotational force does no work, so the total-energy equation receives no Coriolis term (verified bitwise in tests). `f` is either direct SI (`coriolis_f_s1`) or derived from `Ro = U/(f*L)`. |
| C. Unified diagnostics | `lab/core/atmospheric_fv.py::diagnostics` | The Boussinesq invariant family transferred to SI: full-tensor vortex stretching `omega_i (d_j u_i) omega_j`, molecular dissipation `<2 mu_0 sum S_dev^2>` and SGS dissipation `<2 mu_t sum S_dev^2>`, computed from the same `_gradients()` and `S_dev` machinery the RHS uses — so `solver.py`, `boussinesq.py`, `compressible.py` and `atmospheric_fv.py` are now comparable on one invariant set. |
| D. Observed sounding | `lab/core/atmospheric_fv.py::load_sounding_profile` | `sounding_csv`/`sounding_utc` config replaces the isothermal background with the observed OUN 72357 profile (12 or 18 UTC, 20 May 2013): `p(z)`, `T(z)` interpolated onto the vertical grid, density from the ideal-gas law. The well-balanced correction is computed from whichever base state is chosen, and conduction acts on the anomaly `T - T_bg` (reference-state formulation), so the resting observed atmosphere remains an exact discrete equilibrium — measured `1.6e-20` in the RHS norm. |
| Four-branch API | `lab/app.py::UnifiedLab` | `/api/reset` accepts `branch` = `ns | boussinesq | compressible | atmospheric_fv`; `/api/step`, `/api/state`, `/api/export.csv`, `/api/export.json` follow the branch. Shared readouts are aliased onto the same physical invariants; the browser UI got a branch selector. |

New research package: `lab/unified/` (`sounding.py`, `radar_reference.py`,
`run_unified_moore.py`) with this report.

## 2. Cross-branch invariants

`lab/data/stage6_unified_invariants.json` — all four branches evaluated on the
common invariant family (ns/boussinesq/compressible dimensionless,
atmospheric_fv SI; the table documents both without silent rescaling):

| Branch | t (branch units) | kinetic energy | enstrophy | peak vorticity | viscous diss. | SGS diss. |
|---|---|---:|---:|---:|---:|---:|
| ns (control) | 1.5 | 0.490179 | 1.65604 | 13.0391 | 0.00828022 | 0 |
| ns (gyre) | 1.5 | 0.489513 | 1.54767 | 13.0896 | 0.00773836 | 0 |
| boussinesq | 0.3 | 0.499113 | 1.17344 | 11.8114 | 0.0058672 | 0 |
| compressible | 0.012 | 0.515877 | 1.18611 | 12.215 | 0.00594184 | 0 |
| atmospheric_fv (SI, 24³, LES) | 3.093 s | 64.5118 J m⁻³ | 3.5557e-4 s⁻² | 0.159243 s⁻¹ | 1.2824e-8 W m⁻³ | 0.0208332 W m⁻³ |

Vortex stretching (mean) is reported where the branch provides it:
boussinesq `1.4247e-2` (dimensionless), atmospheric_fv `6.2044e-7 s⁻²`.

**Sounding ensemble (R1).** The two committed observed profiles initialize the
same solver as alternative reference states: 12 UTC — 96,600 Pa / 294.75 K at
the surface, 289.14 K at 2 km; 18 UTC — 96,600 Pa / 300.55 K, 289.15 K at
2 km. RMS temperature difference over 0–3 km: **3.465 K** — the observed
daytime boundary-layer warming is preserved as data, not smoothed away.

## 3. Moore coupled case (sounding + Coriolis vs isothermal control)

`lab/data/stage6_unified_moore.json` — both runs at 32³, 500 RK2 steps
(mean dt 0.039 s, final t 19.5 s), LES on, φ-seed initial field:

| Quantity (SI) | `moore_sounding_rotation` | `isothermal_control` |
|---|---:|---:|
| Background atmosphere | observed OUN 72357, 12 UTC | isothermal 288.15 K |
| Coriolis f (35.3125° N) | 8.4302e-5 s⁻¹ | 0 |
| Wall time (500 steps) | 41.0 s | 38.0 s |
| Peak vorticity (s⁻¹) | 0.124959 | 0.125076 |
| Enstrophy (s⁻²) | 2.5956e-4 | 2.5900e-4 |
| Mean radial velocity (m s⁻¹) | −0.029498 | −0.028093 |
| Min radial velocity (m s⁻¹) | −11.2897 | −11.2373 |
| Max speed (m s⁻¹) | 25.3832 | 25.3862 |
| Molecular dissipation (W m⁻³) | 9.309e-9 | 9.288e-9 |
| SGS dissipation (W m⁻³) | 7.479e-3 | 7.873e-3 |
| Max eddy viscosity (Pa s) | 44.10 | 47.33 |
| Temperature-anomaly RMS (K) | 0.0965 | 0.1042 |

Evolution of the sounding+rotation case (from the committed history):

| step | t (s) | peak vorticity (s⁻¹) | mean radial velocity (m s⁻¹) | SGS diss. (W m⁻³) |
|---:|---:|---:|---:|---:|
| 0 | 0.00 | 0.2818 | +0.00012 | 0.02130 |
| 100 | 3.84 | 0.1850 | +0.29288 | 0.01393 |
| 250 | 9.68 | 0.1424 | +0.04519 | 0.01050 |
| 500 | 19.51 | 0.1250 | −0.02950 | 0.00748 |

Interpretation, kept quantitative: the seed's initial adjustment produces a
transient outward radial response (+0.29 m s⁻¹ at t = 3.8 s) which decays and
reverses into the pressure-deficit-driven **inward** motion (−0.029 m s⁻¹),
consistent with the Stage-5 radial controls. The Coriolis effect over this run
is deliberately small: `f·u·t ≈ 8.4e-5 × 25 × 19.5 ≈ 0.04 m s⁻¹` of momentum
rotation — planetary rotation cannot matter at tornado scale in 20 seconds,
and the run documents that instead of hiding it. The observed-sounding
background lowers the near-surface temperature anomaly relative to the
isothermal control (0.0965 vs 0.1042 K) and slightly shifts the dissipation
split; both differences are data-driven, not tuned.

## 4. Radar pair protocol (all pairs `comparable=false`)

`lab/data/stage6_unified_radar_pairs.json`. The observational half derives
SI quantities from the committed KTLX volume and SPC track only:

- A naive global extrema scan of sweep-1 radial velocity finds the folded
  Nyquist extremes (±26 m s⁻¹) **19.9 km apart** — not a vortex. The
  protocol therefore anchors the search to the SPC track geometry
  (strong gates `|v| >= 15 m s⁻¹` within 3 km of the track segment,
  coherent opposite-sign pair with separation <= 2.5 km).
- **Track-anchored couplet:** inbound −21.5, outbound +25.0 m s⁻¹ over
  **107.4 m** gate separation → **0.4331 s⁻¹** gate-to-gate shear, midpoint
  35.3214° N / −97.4130° W — 1.68–1.79 km from the SPC track line, near the
  track's eastern end (consistent with the 20:16 UTC volume being late in
  the tornado's life). Not Nyquist-flagged (limit 26 m s⁻¹), with the
  folding caveat recorded anyway.

Model side (from the sounding+rotation field export): near-surface
vertical-vorticity centroid at (93.8, −93.8, 421.9) m of the model frame,
peak vertical vorticity 0.0836 s⁻¹, peak azimuthal velocity at r = 676 m,
azimuthal-shear proxy 0.0277 s⁻¹.

| Pair | Empirical | Model | Comparable |
|---|---|---|---|
| P1 azimuthal shear (s⁻¹) | 0.4331 | 0.0277 | **false** — beam-geometry gate pair vs model-grid radial gradient; different sampling operators and smoothing lengths |
| P2 peak gate speed (m s⁻¹) | 25.0 | — (no radial projection implemented) | **false** |
| P3 translation speed | — (survey value) | — (fixed-frame run) | **false** — moving frame is ROADMAP R2 |
| P4 core radius (m) | — (damage-survey width is not a velocity radius) | 676.0 | **false** |
| P5 anchor position | 35.3214/−97.4130, 1.68–1.79 km from track | — (no geographic mapping yet) | **false** |

Per plan item (G) the flags stay `comparable=false` until the STAGE-5
limitations (boundary reflection, no terrain/moisture) are resolved and the
forward operators are documented; each pair carries its own rationale, so a
later flip is an auditable event, not an edit.

## 5. Test coverage

`lab/tests/test_unified.py` (20 tests) covers every item: the split
conductivity closure and its DNS-limit identity, Coriolis momentum-exactness
with zero energy contribution, the unified diagnostics (including the exact
solid-rotation limit: enstrophy = 2Ω², dissipation and stretching = 0), the
sounding loader (units, ordering, UTC filtering) and the exact discrete
equilibrium of the observed background (RHS norm < 1e-12), the four-branch
API (state, aliases, CSV/JSON export, validation), synthetic and real radar
couplet searches (sweep-0 emptiness, track anchoring), SPC SI conversions,
and an end-to-end driver integration run. Full repository matrix after the
merge: **90 tests green** (lab 63, legacy snapshot 10, phi research 8,
empirical 9).

## 6. What this is, and what it is not

This is a verified SI core that now initializes from the repository's own
observed sounding, carries the optional planetary Coriolis term, exposes one
diagnostic language across all four physics branches, and produces an
auditable model–observation pair protocol against the committed radar volume
and SPC track. It is the R1 milestone of `docs/ROADMAP.md` plus the
observational half of R2/R3.

It is **not** a validated tornado simulation, and this report does not claim
one: the pairs above are not comparable yet by documented reasons, the run is
fixed-frame, and moisture, terrain, non-reflecting boundaries and
storm-following remain open (ROADMAP R2–R4). Those items are engineering
work with known inputs — not missing data.

## 7. Reproduce

```bash
cd lab
PYTHONPATH=. python -m pytest tests -q                       # 63 tests
PYTHONPATH=. python unified/run_unified_moore.py --grid 32 --steps 500 \
    --spectral-steps 60 --atmospheric-steps 60               # rewrites all protocols
python app.py --branch atmospheric_fv --port 8000            # unified API + UI
```

Protocols: `lab/data/stage6_unified_invariants.json`,
`stage6_unified_moore.json`, `stage6_unified_radar_pairs.json`, plus the two
field exports `stage6_unified_moore_<case>_fields.npz`.
