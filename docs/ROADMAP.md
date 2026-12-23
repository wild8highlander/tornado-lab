# Roadmap — from the two-stage laboratory to full tornado construction

**Status, 2026-12-23.** The two-stage restructure is **merged on `main`**
(cdd187a): Stage 1 is the verified core (`lab/core`, `lab/validation`,
`lab/unified`), Stage 2 is the tested extension layer (`lab/stage2`,
sections 2.1-2.6, 86 tests). The Stage-6 coupling milestones R1-R4 are
**implemented and committed** with their protocols
(`lab/data/stage6_r2_seed.json`,
`empirical/data/curated/stage6_r3_comparison.json`,
`lab/unified/STAGE6_UNIFIED_REPORT.md`); R5 (machine learning) and R6
(release) remain open. Since the merge, two Stage-2 events changed the
frontier:

- **2.2 lattice matrix verified** (2026-12-23): the energy-row repair fixed
  the wrap-face double counting, the wall-pressure brick, the viscous chain
  rules and added the conduction block; the directional check improved from
  the superseded 0.393 to **5.7e-8** — the double-precision
  finite-difference noise floor of the RHS itself. The semi-discrete
  Jacobian of the repository's own scheme is now an exact, tested object.
- **2.6 tornado construction set added** (2026-12-23): balanced tornado
  states on the lattice (closed-form gradient-wind deficit, discrete
  pressure response, exact holding force), the linear spectrum through the
  2.2 matrix, and the surface-heat-flux driving knob
  (`lab/stage2/docs/STAGE2_TORNADO.md`, protocol
  `lab/stage2/data/stage11_tornado_state.json`).
- **2.7 + 2.8 integrated, 2.9 console added** (2026-12-23, later the same
  day): the owner's Grok-workspace Stage-9 Π-needle stabilizer drop-in and
  the Stage-11 vortex-core stability package are merged verbatim as Stage-2
  sections 2.7 and 2.8 (13 + 7 tests; protocols
  `stage9_pi_antenna.json`, `stage11_vortex_core{,_sweep}.json`), and the
  repository gained a visualization console `app/` (Vite + React +
  three.js) whose browser twins reproduce both Python protocols from their
  own formulas — `npm run selftest` in `app/` is the cross-language
  certificate.

The roadmap below is therefore rebuilt around the question the owner set:
**what is missing so that full tornadoes can be built, mathematically and
then numerically, in this lattice.** Every milestone consumes committed
files, produces a committed JSON protocol and a test, and has explicit
acceptance criteria. Nothing beyond the statuses above is claimed as done.

## Why the foundation is now sufficient

A tornado in this lattice needs four things, and all four exist:

1. **A verified discrete scheme.** The SI finite-volume core with its
   well-balanced hydrostatics, and — since the 2.2 repair — its exact
   semi-discrete Jacobian `A(q)`, so any constructed state can be analysed
   linearly, not only simulated.
2. **A constructible tornado state.** 2.6 builds the barotropic
   gradient-wind vortex with its closed-form deficit, holds it exactly
   (`C = -rhs`), and measures its linear stability. The identities
   (`dp/dr = rho u_theta^2/r`, Stokes circulation, core vorticity) are
   tested to machine precision.
3. **The observed anchors.** The Moore 2013 corpus (two Norman soundings,
   the KTLX volume, the SPC track) already bounds the seed scale, fills the
   moist background and feeds the comparability protocol.
4. **The honest limits, measured.** The 2.6 protocol documents the scheme's
   numerical viscosity (`nu ~ 0.5 a dx`) as the balance floor at vortex
   cores, and 2.4 documents the sub-grid needle boundary. Both are now
   first-class milestones (T2, T4) instead of silent gaps.

## Track T — the tornado track

### T1 — Warm-core stratified equilibrium

**Inputs:** `lab/stage2/tornado_state.py` (committed). **Effort:** S.

- **Work items:** extend the constructed state with the density
  perturbation the vertical momentum of a stratified vortex requires,
  `rho' = -(1/g) dz p'` (the repository's own ideal-gas closure converts it
  to the energy row); keep the depth-uniform machinery as the control; the
  radial balance error aloft (currently `O(Delta rho/rho)` ~ 15 % on the
  Moore column) becomes the acceptance metric against the barotropic
  control.
- **Acceptance:** protocol `lab/stage2/data/stage12_warm_core.json` with the
  radial-balance error profile of both variants; the z-momentum rows stay at
  the well-balanced level (`< 1e-9`); a test in
  `lab/stage2/tests/test_tornado_state.py`.

### T2 — Tornado-scale resolution ladder

**Inputs:** `lab/stage2/tornado_state.py` (the state construction and hold
run at any grid; only the spectrum needs the 2.2 matrix and its memory
budget). **Effort:** M-L.

- **Work items:** the construction set at tornado-scale cores — rc = 300 m
  wants `dx <= 150 m`, i.e. the 40^3-96^3 ladder on the 6 km box; measure
  the first-order residual convergence the 2.6 protocol already observed
  (8^3 -> 16^3 halving), the discrete vorticity overshoot, and the hold
  magnitude against grid refinement; the spectrum stays on grids the 2.2
  matrix can assemble (<= 24^3 on the reference machine, recorded per run).
- **Acceptance:** a resolution-difference table in
  `lab/stage2/data/stage13_resolution.json` (state metrics and residual /
  forcing per rung); no convergence claim beyond the measured first-order
  trend.

### T3 — Genesis scenario: heated boundary layer, stretching amplification

**Inputs:** 2.6b `SurfaceHeatedAtmosphere`, the 2.6 balanced mesocyclone,
the 2.1 omega-z budget diagnostics. **Effort:** M.

- **Work items:** drive the observed moist background with a surface heat
  flux, embed the balanced vortex, release the hold after the boundary
  layer develops, and measure the near-surface vorticity amplification the
  repo already diagnoses (the omega-z budget and the stretching invariants
  of 2.1); audit the discrete energy budget against the verified 2.2
  Jacobian.
- **Acceptance:** protocol `lab/stage2/data/stage14_genesis.json` with the
  amplification history and the energy-budget closure residual; the report
  states explicitly that this is the stretching *mechanism* measured in the
  lattice, not a claim that a real tornado forms at these resolutions.

### T4 — Two-way needle coupling

**Inputs:** 2.3 needle ensemble and 2.4 coupling preflight (currently
one-way, constructed perturbation); the needle `feedback_force` already in
`lab/stage2/needles.py`; the 2.7 Π-antenna drag closure and its γ-rate
(the certified decay law of the translational mode). **Effort:** M.

- **Work items:** close the loop — the needle ensemble's tangential stress
  enters the held dynamics as a documented sub-grid momentum source with a
  stability boundary measured by the 2.2 matrix at the coupled state (the
  antenna-gain spectrum of 2.3b is the tool).
- **Acceptance:** protocol `lab/stage2/data/stage15_needle_feedback.json`
  with the stability boundary and the feedback-force audit; the 2.4 honest
  boundary note (a needle diameter spans ~0.02 cells at the committed
  spacing) stays attached.

### T5 — Observation-anchored design parameters

**Inputs:** `empirical/data/curated/radar_indicators.csv`, the R2
radar-bounded seed protocol, 2.6. **Effort:** S.

- **Work items:** the 2.6 design parameters (`u_max`, `rc`) currently
  default to construct values; anchor them to the observed circulation —
  the radar-derived azimuthal shear and the SPC track width give the
  bound, the moving-frame machinery gives the frame.
- **Acceptance:** protocol `lab/stage2/data/stage16_anchored_state.json`
  with the observed-vs-design parameter table and the comparability-manifest
  extension per `CONTRIBUTING.md` rule 5.

## Track R — the remaining coupling milestones

### R5 — Machine-learning lane (surrogates and priors)

- **Inputs:** the wide SPC catalog (73,458 tracks) and curated indicator
  tables; task formulations in [`MACHINE_LEARNING.md`](MACHINE_LEARNING.md)
  (A environment->motion, B radar-field CNN, C physics-informed prior,
  D climate time series).
- **Role now:** fast surrogates that pre-screen T2/T3 configurations, and
  priors for the T5 anchored states.
- **Acceptance:** splits stratified by year/event to prevent leakage;
  documented metrics; a pointer entry in `lab/unified/STAGE6_REPORT.md`.
- **Effort:** M-L.

### R6 — Release protocol

- **Work items:** freeze the T1-T5 and R1-R4 configurations, finalise
  `lab/unified/STAGE6_REPORT.md` and `lab/stage2/STAGE2_REPORT.md`, tag the
  release, update `CITATION.cff` / the Zenodo deposit so the DOI covers the
  two-stage laboratory with the tornado construction set.
- **Effort:** S.

## Asset -> milestone map

| Asset (committed path) | Used by |
|---|---|
| `lab/stage2/tornado_state.py` (+ protocol stage11) | T1-T5 |
| `lab/stage2/lattice.py` (2.2, verified) | T1-T4 spectrum, T4 stability |
| `lab/stage2/surface-flux mixin` (in tornado_state.py) | T3 |
| `lab/stage2/needles.py` (ensemble, feedback force) | T4 |
| `lab/stage2/pi_needles.py` (2.7 stabilizer, γ-closure) | T4 (the antenna gain enters the coupled-state spectrum) |
| `lab/stage2/vortex_core_stability.py` (2.8 Rayleigh/modal harness) | T1/T2 diagnostics, benchmark lane for the linearized-NS eigenproblem |
| `app/` (2.9 console, verified browser twins) | demonstration + cross-language certificate for 2.7/2.8 |
| `lab/stage2/full_functions.py` (omega-z budget, stretching) | T3 |
| `empirical/data/curated/radar_indicators.csv` | T5, R2 |
| `empirical/data/curated/moore_soundings.csv` | T1-T3 backgrounds |
| `lab/unified/moving_frame.py` (radar-bounded seed) | T5 |
| `docs/MACHINE_LEARNING.md` (tasks A-D) | R5 |
| `lab/data/stage6_r2_seed.json`, `stage6_r3_comparison.json` | T5 |

## What was retired from the previous roadmap

The old Stage-6 roadmap carried R1-R4 as open work; they are implemented
with committed protocols and live in `lab/unified/` (their specification
text is preserved in the git history of this file and in the reports). The
"out of scope" list of that roadmap said microphysics and latent heating
require formulas the repository does not contain — that scope rule still
stands for **imported** closures; what changed is that the construction set
now builds the vortex state mathematically from the repository's own
relations, and the surface heat flux drives convection through the
repository's own Fourier closure. No saturation-vapour-pressure, latent-heat
or rain-drop formula has been imported, and none is planned.

## Principles

1. **Assets before ambition.** A milestone starts only when its input files
   are already committed (all T1-T5 and R5 inputs are, today).
2. **Protocols, not prose.** Every numeric statement ships as a committed
   JSON protocol plus a test.
3. **Design parameters are declared, not hidden.** The 2.6 profile is a
   declared construct; its consequences are derived identities — the same
   discipline the needle constants established.
4. **Comparability is earned per pair.** `comparable=false` is the default;
   the flip is an audited event.
5. **Reports keep their history.** Stage reports are not retro-edited;
   new results go to dated addenda and new sections.
