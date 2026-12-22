# Stage 9 — the needle antenna lattice (invented construct, documented)

> **Two-stage system note:** this brick is **Stage 2, sections 2.3b–2.3c** of the unified laboratory (`lab/stage2/STAGE2_REPORT.md`). It was formerly tracked as the standalone working stage "Stage 9 (needles + derivation)"; the numbering here is kept for provenance only.

**Status: brick 2 (aperture weight matrix + ladder 24→48→96) implemented and
tested 2026-12-22.** This stage implements the repository owner's proposal: a
vertical array of sub-grid "needles" along the tornado trunk — antenna-like
probes that read and hold the vortex structure while the storm moves.  The
construct is invented for this repository and does not exist in the
literature; this document states exactly what it is, what it measures, and
what it does **not** claim.

## 1. The owner's design parameters, mapped to SI

The owner specified the needles on the repository's dimensionless `2*pi`
torus:

| Parameter | Torus value | SI mapping | Value on this domain |
|---|---|---|---|
| thickness | `pi/1200` | `lx * (pi/1200) / (2*pi) = lx/2400` | **2.5 m** (6 km domain) |
| length | `pi/30` | `lz * (pi/30) / (2*pi) = lz/60` | **50 m** (3 km domain) |
| count | `2*pi / (pi/30)` | — | **60 needles**, stacked ground → top |

The trunk axis is the model frame origin — the observed radar couplet
midpoint the Stage-6 moving frame already anchors — so the needle array and
the radar live on one axis by construction.

## 2. What the needles do (repository operators only)

1. **Antenna sampling.**  Each needle reads the field at its axis point by
   trilinear interpolation — the same sampling convention as
   `forward_operator.sample_trilinear`.  The weights form the sparse
   observation matrix `H` (60 × ncells); the needle layer is a matrix object
   from the start.  `H` is verified bit-for-bit against the repository's own
   sampler (2.2e-16).

2. **Aperture weight matrix (brick 2).**  The aperture is no longer metadata:
   each needle reads the field through its own cylindrical aperture (radius
   2.5 m, length 50 m), discretised as the weight matrix `W_ap` (rows =
   needles, columns = cells).  The measure is built from the repository's
   trilinear sampler only: `n_r` equal-area rings sampled at the equal-area
   midpoint radii `r_i = r_n*sqrt((i+1/2)/n_r)`, `n_a` half-offset azimuthal
   midpoints per ring (first moments vanish by symmetry), `n_z` midpoint
   slabs along the length, weight `1/(n_r n_a n_z)` per point (default
   3×6×4 = 72 points).  Verified properties (tests): rows sum to 1
   (2.2e-16), constants and linear fields read exactly the axis value, the
   disk moment `<x^2> = r_n^2/4` is exact, the fourth moment converges to the
   continuum disk value, and each row equals the quadrature average of the
   repository's own point sampler.  Quadrature points outside the cell-centre
   span clamp to the boundary interval — the sampler's own edge rule.

3. **Needle signals.**  Per needle: u, v, w, omega_z — read through `W_ap`
   (aperture) and through `H` (point), so the aperture-vs-point bias is a
   measured quantity, not metadata.  Committed in
   `lab/stage2/data/stage9_needles.npz` (single grid) and
   `lab/stage2/data/stage9_needle_ladder.npz` (ladder).

4. **Trunk reconstruction.**  Per needle the vorticity-weighted core
   centroid in a grid-resolved window gives the trunk centerline; the
   centerline gives the tilt and the wander against the observed anchor.
   On an analytic on-axis vortex the reconstruction is exact (wander 0,
   tilt 0); on a displaced vortex the centroid moves toward the true centre.
   The reconstruction window stays grid-resolved (2*dx) and is independent
   of the aperture.

5. **Antenna matrix.**  `G = H_state A H_state^T` — the needle-signal
   propagator through the Stage-8 lattice matrix, now with the aperture
   sampler.  Reported with its spectrum on every ladder grid where the
   Stage-8 assembly fits the memory guard (`--antenna-max-grid`, default 48).

6. **Antenna feedback** (optional, **off**).  A body force that recentres
   each needle's vorticity centroid toward the trunk axis: it vanishes
   exactly on the axis and points home when the core wanders.  This is the
   owner's stabilisation idea as an explicit invented closure; the driver
   reports its norm but never applies it inside the verified dynamics.

## 3. The aperture ladder 24 → 48 → 96 (same physical horizon, 1.206 s)

Steps per grid: `round(horizon / stable_dt)` with the solver's own CFL step
(24 / 48 / 97 steps; t_end 1.206 / 1.203 / 1.213 s).  Everything below is
committed in `lab/stage2/data/stage9_needle_ladder.json`.

| grid | dx (m) | wander start → end (m) | tilt end (deg) | aperture bias wz max / mid-trunk (1/s) | antenna G spectrum (aperture sampler) |
|---|---|---|---|---|---|
| 24 | 250 | 413.8 → 405.6 | 0.97 | 5.6e-4 / 1.8e-4 | −1.238 … +0.032 (Frob 4.92) |
| 48 | 125 | 403.0 → 381.4 | 0.42 | 2.0e-3 / 1.7e-4 | −1.096 … +0.042 (Frob 6.10) |
| 96 | 62.5 | 386.9 → 375.1 | 0.49 | 2.3e-3 / 1.4e-4 | skipped: assembly ≈ 8× the 48³ nnz does not fit the memory guard |

**Wander convergence.**  The trunk wander against the observed anchor
converges at the observed order 1.95 ≈ 2 (differences 24.2 m then 6.3 m per
doubling; Richardson extrapolation puts the limit near 373 m).  This is the
observed behaviour of a short-horizon diagnostic under the committed
protocol, not a formal convergence proof.

**Where the aperture signal lives (measured, per needle).**

- The **disk** part of the aperture (radius 2.5 m) is *exactly* invisible on
  every even grid: the trunk axis sits midway between cell centres, the disk
  never crosses an interpolation brick, and the half-offset quadrature makes
  every bilinear term vanish — measured max |W_disk − H| = 4.2e-17 on the
  committed fields.
- The entire aperture signal comes from the **50 m body**: it is
  concentrated in the ground/top needles (whose slabs clamp to the boundary
  interval) and in mid-trunk needles whose slabs cross a brick boundary
  (mid-trunk wz bias 1.4–1.8e-4 1/s, ~0.15 % of the signal rms).
- Consequence: the aperture readout switches on as the grid refines toward
  dz ≈ 50 m (grid ≈ 60); at grid 96 the needle body spans 1.6 cells and the
  z-average is a genuine antenna effect, not an error.

## 4. What is NOT claimed

- **No claim that the atmosphere contains such needles.**  The construct is a
  diagnostic/anchoring layer invented for this repository; its physical
  interpretation as stabilising "antennas" is a hypothesis of the owner, not
  an established mechanism.
- **No convergence claim for the trunk structure.**  The wander converges at
  order ~2 under this protocol; that is the diagnostic's grid sensitivity,
  not a proof that the model tornado is converged.
- **The feedback is not validated physics.**  It is a Penalty-style
  recentring closure invented here; it is off by default and reported
  separately.
- **The antenna matrix at grid 96 is not computed** (memory guard); its
  absence is recorded in the ladder JSON with the reason, not hidden.

## 5. Scope rule

Every relation is the repository's own: the trilinear sampler of
`forward_operator.py`, the cell gradients of `atmospheric_fv.diagnostics`,
the Stage-8 lattice matrix, and the committed moving-frame anchor.  The
aperture measure is arithmetic over the same sampler.  No formula is
imported.

## 6. Reproduction

```bash
cd lab
python -m pytest tests/test_needles.py -q                     # 13 tests
python stage2/run_needles.py --grid 24 --steps 24     # v1 protocol
python stage2/run_needles.py --ladder 24,48,96        # aperture ladder
python stage2/run_needles.py --ladder 48,96           # owner's ladder
```

Outputs: `lab/stage2/data/stage9_needles.json/.npz` (single grid),
`lab/stage2/data/stage9_needle_ladder.json/.npz` (ladder).

## 7. Brick 3 — the analytic derivation and the inevitability audit

**Status: implemented and tested 2026-12-22 (`needle_derivation.py`,
`run_stage9_derivation.py`, `tests/test_needle_derivation.py`).**  The owner
demanded proof that the two torus constants (`pi/1200`, `pi/30`) are not
arbitrary but fall out of the matrix, the grids and the full functions.
Brick 3 rebuilds the aperture weight matrix in **closed form** and audits
the constants against every condition the machinery imposes.  Nothing is
tuned; every number below is computed or proved.

### 7.1 The closed-form weight matrix (the analytic object)

The brick-2 matrix integrates the repository's trilinear sampler over
quadrature points.  Brick 3 computes the same linear functional **exactly**:
the z-weights of one needle are the exact antiderivative differences of the
sampler's clamped tent weight over the needle span (`z_profile_weights`),
and on even grids the disk part collapses identically to the point sampler
(radius drops out — theorem 3 below).  Verified against the brick-2
quadrature on the committed ladder: max |W_quad − W_closed| = 1.7e-16 /
3.1e-03 / 1.6e-03 at grids 24 / 48 / 96 — machine-exact at 24, second-order
quadrature error on the refined rungs where spans cross interpolation kinks
asymmetrically.  The closed form is the reference; the quadrature remains
the brick-2 protocol.

### 7.2 The theorems (all verified in tests to machine precision)

1. **Exact tiling.**  "Needles along the whole trunk" forces `N*ell = 2*pi`
   with integer `N`; the SI length is `lz/N`.  `pi/30` and `N = 60` are the
   same single choice.
2. **Switch-on lock.**  The needle footprint in axial cells is exactly
   `n/N`; the rung where the body spans exactly one cell is `n* = N = 60`.
   On the committed doubling ladder {24, 48, 96} the owner's ladder 48->96
   is the *only* rung pair that brackets the lock.
3. **Aperture invisibility (exact).**  On even grids the axis sits at a
   brick centre; any disk of radius below half a cell reads every
   trilinear field exactly as the axis point.  The radius enters nothing
   measurable on the committed ladder (margin 12.5x at grid 96:
   dx/2 = 31.25 m vs 2.5 m).
4. **Point probe vs antenna.**  A needle whose span contains no kink reads
   the interpolant at its midpoint exactly (point probe); a needle whose
   span crosses a kink is a genuine average.  The measured antenna
   fraction per rung equals the footprint `n/N` capped at 1:
   0.414/0.4 vs 0.793/0.8 vs 1.000/1.6 (fraction/footprint at 24/48/96).
   The switch-on grid `n* = 60` is exactly where the array turns from
   point probes into an antenna lattice.
5. **Null mode (continuous antenna).**  The continuous span average of
   length `lz/N` has response `sinc(m*pi/N)` with exact nulls at `m = N`
   (verified by direct integration, 1.8e-16).  The sampled readout
   converges to this filter at second order; the null mode `m = 60` is
   beyond every committed rung's Nyquist (60 > 48) and cannot appear there.
6. **Conditioning.**  The needle Gram `S = W W^T` is full rank iff
   `N <= nz`.  At the finest rung (where the array works as an antenna)
   the owner's lattice has Gram condition number **2.40**.

### 7.3 The grid-algebra identities of the radius

With the count fixed, the radius `pi/1200` satisfies exact identities on
the committed geometry: radius = `dx(96)/25` = 2.5 m, radius = `dz(60)/20`
(one twentieth of the switch-on cell), diameter = `dx(48)/25` = 5 m.
Torus aspect (length/radius) = 40 exactly.

### 7.4 The audit: what is forced, what is design choice

| Candidate postulate | Computed answer | Verdict |
|---|---|---|
| axial Nyquist of the trunk | the 1e-3 floor reaches the grid Nyquist on every rung (M ~ n/2: grid noise); demand `N ~ n` | rejected as a derivation; the needles sample *below* the noise band on purpose — the design filter `sinc(m*pi/60)` attenuates it (0.234 at m = 48, null at 60) |
| largest exactly-invisible aperture | `dx(96)/2` = 31.25 m | rejected: the owner's 2.5 m is a 12.5x margin inside the window, not the threshold |
| switch-on inside the committed ladder | `n* = N` in (48, 96) plus midpoint transversality on all rungs: 64 admissible counts | constrains; does not pin |
| Gram conditioning optimum | full-rank band `N <= nz`; kappa(60) = 2.40 at rung 96 | consistent; the owner's lattice is well conditioned exactly where it operates |
| trunk reconstruction | error at N = 60 is 0.32% / 0.36% / 0.28% of the trunk rms (24/48/96) | the coherent trunk is captured; finer counts reduce it further, so N = 60 is the antenna compromise, not a reconstruction optimum |

**The verdict, stated honestly.**  The two owner constants contain exactly
**two independent design degrees of freedom**: the needle count `N = 60`
and the radius-to-length ratio `1/20`.  Everything else — `pi/30`,
`pi/1200`, `lz/60` = 50 m, `lx/2400` = 2.5 m, `dx(96)/25`, `dz(60)/20`,
the footprints 0.4/0.8/1.6, the switch-on grid 60, the null mode 60, the
12.5x invisibility margin — is an analytic consequence, verified to
machine precision by the closed form and the tests.  The audit also
computes, and reports, what the natural candidate postulates would give
instead, so nothing is hidden: the constants are structurally inevitable
*given the design intent* (exact trunk tiling, sub-grid invisible aperture,
switch-on inside the committed ladder, antenna filter against the grid
band), and the repository now verifies every consequence automatically.

Reproduction:

```bash
python -m pytest tests/test_needle_derivation.py -q          # 17 tests
python stage2/run_needle_derivation.py --ladder 24,48,96    # the audit
```

Outputs: `lab/stage2/data/stage9_needle_derivation.json/.npz`.
