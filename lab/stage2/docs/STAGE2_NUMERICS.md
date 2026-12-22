# Stage 7 — matrix operator layer and the full derived-function suite

> **Two-stage system note:** this brick is **Stage 2, section 2.1** of the unified laboratory (`lab/stage2/STAGE2_REPORT.md`). It was formerly tracked as the standalone working stage "Stage 7"; the numbering here is kept for provenance only.

**Status: implemented and verified 2026-12-22.** The numerics that were missing
between "the physics exists" and "the physics is computable" now exist, are
tested, and have already been run on the committed Stage-6 data — no new
solver runs were needed.

**Scope rule.** Stage 7 uses only the discrete operators the repository
already has: the difference coefficients of `np.gradient` (the same stencil
`atmospheric_fv.diagnostics` uses) and the `1/h` face differences of the
finite-volume flux divergence in `atmospheric_fv.rhs`.  Assembling those
coefficients into sparse matrices is bookkeeping, not a new numerical method:
every entry is a number the repository already multiplies by.  No implicit
time-integration scheme and no elliptic iterative solver is imported; the
only inversion is the direct solution of the discrete Poisson equation those
operators define.  No parcel-ascent (CAPE) formula is used — the repository
has none — so the committed reported indices are read instead.

## 1. Why this stage exists

Stage 6 added the physics: the observed moist background, the storm-relative
moving frame and the radar forward operator.  But the derived quantities that
make a tornado study quantitative were still hand-coded `np.gradient` slices:
there was no way to invert an elliptic problem on the model grid and no
complete set of derived fields.  The physics had outrun the numerics.  Stage 7
closes that gap with two modules built on this repository's own grid
conventions (cell-centred `(nx, ny, nz)`, `dx = lx/nx`, centres
`(i+1/2)dx − lx/2`), so the matrix layer and the existing diagnostics describe
the same discrete world by construction.

## 2. `lab/stage2/operators.py` — the sparse matrix layer

- **Face gradient / divergence pair.** Per axis a sparse `(n+1)×n` matrix `G`
  maps cell-centred values to face differences with closed boundary rows
  (zero normal flux). The true divergence of a face flux is exactly `−Gᵀ`;
  the conservative update form `dφ/dt = −div f` is exactly `Gᵀ f` with zero
  column sums. Identity `Σ φ·div(Gφ) = −Σ|Gφ|²` holds to round-off (tested).
- **Kronecker Laplacian.** `∇² = div∘grad = −Σ GᵀG` assembled per axis;
  constants span its nullspace; column sums vanish to 2.7e-20 (tested).
  The shifted-cosine `cos(π(x+lx/2)/lx)` is verified to be an **exact discrete
  eigenmode** (residual 1.2e-19), which anchors the manufactured-solution
  tests.
- **Poisson inversion.** `poisson(rhs)` solves `∇²φ = rhs` with the constant
  mode gauged away (mean removed, one node pinned on the SPD operator `−∇²`,
  result re-centred) by a direct sparse LU solve. A discrete-consistent
  right-hand side is recovered to 4.3e-15; an analytic rhs gives the correct
  O(h²) dispersion error (0.32% at h = 100 m, tested).
- **Cell-centred gradient matrices** equal to `np.gradient(., edge_order=2)`
  to 5.5e-17 (tested), giving the existing diagnostics and the new operator
  layer identical derivative conventions; the discrete curl is assembled from
  them, and `curl(grad) = 0` exactly.
- **Horizontal streamfunction.** Per-level 2-D inversion of `ωz`; the
  `(u, v) = (∂ψ/∂y, −∂ψ/∂x)` reconstruction is divergence-free to ~1e-15
  (tested) because the discrete mixed derivatives commute.

## 3. `lab/stage2/full_functions.py` — the complete derived-field set

- **Vorticity components** and the **full ωz budget** (advection, stretching,
  tilting, optional viscous diffusion) — the tornado-genesis terms.
- **Pressure perturbation** `p′ = p_model − p_bg(z)`, the solver's own
  pressure field minus the committed hydrostatic background at the same
  height. On an analytic solid-body vortex the minimum of `p′` is collocated
  with the `ωz` maximum within one cell (the tornado-core low-pressure
  signature; tested).
- **Helicity density** `V·ω` and its storm-relative variant.
- **Storm-relative helicity** over 0–3 km from the observed wind profile with
  the committed moving-frame velocity as storm motion; verified against the
  analytic linear-shear integral `SRH = −cv · S · H` (tested).
- **Reported convective indices** (MUCAPE, MUCIN, LCL height, precipitable
  water) read verbatim from `empirical/data/curated/moore_sounding_indices.csv`,
  plus the **theta-e lapse-rate diagnostic** `dθe/dz` from the committed
  `theta_e_k` column (negative minimum marks a potentially unstable layer).
  No parcel-ascent CAPE is computed: the repository contains no moist-adiabat
  or LCL formula.
- **Column water** (vapour, kg m⁻²) — the exact `moisture_diagnostics` formula.

## 4. Computed results on the committed Stage-6 snapshot

`python stage2/run_full_functions.py` (from `lab/`) computes the
whole suite on `lab/data/stage6_r2_moore_moist_fields.npz` (24³, t = 1.206 s)
and commits `lab/stage2/data/stage7_full_functions.npz` + `.json`. Highlights:

| Quantity | Value |
|---|---:|
| max vertical vorticity | 0.1742 s⁻¹ |
| pressure perturbation p′ (min / max) | −4856.3 / +4067.4 Pa |
| ωz-budget closure residual (rms) | < 1e-15 s⁻² |
| streamfunction reconstruction divergence (rms) | ~1e-15 s⁻¹ |
| column water vapour | 21.60 kg m⁻² (matches the Stage-6 report) |
| reported MUCAPE 12 UTC / MUCIN | 4434.8 J/kg / −42.0 J/kg |
| reported MUCAPE 18 UTC / MUCIN | 3316.2 J/kg / 0.0 J/kg |
| LCL height 18 UTC | 1167 m |
| theta-e lapse minimum (18 UTC) | −103.6 K/km at 1484 m (unstable layer present) |
| SRH 0–3 km, 12 / 18 UTC (committed storm motion 9.108, 2.789 m s⁻¹) | 288.8 / 123.5 m² s⁻² |

The pair of soundings tells one coherent story read entirely from the
curated OUN 72357 rows: the 12 UTC morning profile is strongly capped (MUCIN
−42 J/kg), by 18 UTC the cap is gone (MUCIN 0 J/kg) and the reported
instability supports the evening supercells.  The `p′` minimum of the
early-time snapshot sits in the bottom layer where the seed circulation
interacts with the impermeable wall; the analytic solid-body test carries the
core-collocation claim, not this transient.

## 5. Test inventory

`lab/stage2/tests/test_operators.py` (11 tests) and `lab/stage2/tests/test_full_functions.py`
(10 tests) cover every identity above plus end-to-end suite runs on the
committed snapshot. Full repository status at the time of writing: **lab 112,
empirical 13 — 125 passed, 0 failed.**

## 6. Known limitations (documented, not hidden)

- The elliptic inversion is a closed-box Neumann diagnostic; the solver's
  lateral boundaries are characteristic/open, so `p′` is a field difference,
  not a dynamic pressure solve of the flow.
- The Laplacian is second-order; the cell-centred stencil is not the solver's
  face-staggered momentum stencil (the two share the same grid and the same
  `np.gradient` derivative convention, but not the same control volumes for
  momentum).
- The convective indices are the committed reported values; no parcel ascent
  is recomputed. SRH integrates the observed profile linearly to 3 km AGL.
- The vorticity budget uses the dry-core density convention for the
  Coriolis-free form; `nu > 0` adds the operator-layer Laplacian of `ωz`
  rather than the solver's split molecular/SGS viscosity.
