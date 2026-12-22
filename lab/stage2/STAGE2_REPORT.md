# Stage 2 — Extensions report (unified)

**Date:** 2026-12-22 · **Status:** all five sections implemented, tested and
committed with reproducible protocols · **Parent system:** Stage 1 core
(`lab/STAGE1_CORE.md`)

Stage 2 turns the formerly separate working stages (Stage 7 numerics, Stage 8
lattice + mixed needles, Stage 9 needles/derivation/coupling, Stage 10 vortex
grid lab) into **one coherent extension layer** on top of the Stage-1 core.
Everything lives in `lab/stage2/`, is imported as the `stage2.*` package, and
ships its own test suite (`lab/stage2/tests/`, 72 tests), committed protocols
(`lab/stage2/data/`) and per-brick methodology documents (`lab/stage2/docs/`).

**Scope rule (inherited from Stage 1).** No formula is imported from the
literature: every operator, closure and constant is derived from relations
already present in the repository or from algebraic identities of the
committed data. Where a brick is explicitly experimental (2.2) or a
reduced-order construct (2.3a), that status is written down in its protocol —
not hidden.

## 2.1 Numerics: matrix operators + full derived functions

Code: `lab/stage2/operators.py`, `lab/stage2/full_functions.py`,
`lab/stage2/run_full_functions.py` · Tests: `test_operators.py` (16),
`test_full_functions.py` · Protocol: `lab/stage2/data/stage7_full_functions.{json,npz}`
· Methodology: [`docs/STAGE2_NUMERICS.md`](docs/STAGE2_NUMERICS.md)

The sparse matrix-operator layer of the repository's own grid (adjoint
gradient/divergence pair, Kronecker Neumann Laplacian with a verified discrete
eigenmode, direct Poisson inversion, divergence-free streamfunction
reconstruction) plus the complete derived-function suite (ωz budget with
advection/stretching/tilting, pressure perturbation, helicity, storm-relative
helicity, committed reported convective indices, theta-e lapse, column water).
Computed on the committed Stage-6 Moore snapshot: ωz-budget residual RMS
**2.0e-20 s⁻²**, circulation-reconstruction divergence RMS **3.4e-18 s⁻¹**,
p′ min **−4856 Pa**, column water **21.60 kg m⁻²**, SRH **288.8 / 123.5 m² s⁻²**
(12/18 UTC), reported MUCAPE **4434.8 / 3316.2 J kg⁻¹**, MUCIN **−42.0 / 0.0
J kg⁻¹**.

## 2.2 Lattice matrix (experimental)

Code: `lab/stage2/lattice.py`, `lab/stage2/run_lattice.py` · Tests:
`test_lattice.py` · Protocol: `lab/stage2/data/stage8_lattice.json` ·
Methodology: [`docs/STAGE2_LATTICE.md`](docs/STAGE2_LATTICE.md)

The lattice matrix of the repository's own discrete scheme — per-brick
Jacobians assembled into one operator on the 8³ reference grid (3072×3072,
127,604 nonzeros, assembly 0.04 s). Verified blocks: shear-aware Rusanov face
Jacobian, Neumann-wall rows, moisture advection rows. The energy row is
**documented as experimental** (directional check relative error 0.393 at the
committed test configuration) — an honest open item, not a silent failure.

## 2.3 Needle models (reduced-order construct + antenna lattice + analytic derivation)

### 2.3a Mixed-needle ensemble (reduced-order)

Code: `lab/stage2/needle_model.py`, `lab/stage2/run_needle_ensemble.py` ·
Tests: `test_needle_model.py` · Protocol:
`lab/stage2/data/stage8_needle_ensemble.json` · Methodology:
[`docs/STAGE2_NEEDLE_MODEL_RU.md`](docs/STAGE2_NEEDLE_MODEL_RU.md)

Geometric reduced-order model of sub-grid vortex "needles" with three
simultaneously present classes (core / wave / subvortex dominant). Four
committed scenarios; all contain all three classes, only the relative
circulation mix changes.

### 2.3b Needle antenna lattice + aperture ladder

Code: `lab/stage2/needles.py`, `lab/stage2/run_needles.py` · Tests:
`test_needles.py` · Protocols: `lab/stage2/data/stage9_needles.{json,npz}`,
`stage9_needle_ladder.{json,npz}` · Methodology:
[`docs/STAGE2_NEEDLES.md`](docs/STAGE2_NEEDLES.md)

Trilinear aperture weight matrix (weights sum to 1; constants and linear
fields read exactly; disk moments match the continuum disk), trunk
reconstruction to **60 needles with core** (tilt 0.970°, wander max 405.6 m /
mean 251.7 m) and the 24→48→96 aperture-resolution ladder with committed
per-rung verdicts.

### 2.3c Analytic derivation and inevitability audit

Code: `lab/stage2/needle_derivation.py`, `lab/stage2/run_needle_derivation.py`
· Tests: `test_needle_derivation.py` · Protocol:
`lab/stage2/data/stage9_needle_derivation.{json,npz}` · Methodology:
[`docs/STAGE2_NEEDLES.md`](docs/STAGE2_NEEDLES.md) (section 7)

Closed-form rebuild of the aperture weight matrix (exact antiderivative of the
sampler's clamped tent weight) and an audit that the two torus constants are
not arbitrary: the committed verdict leaves exactly **two independent design
degrees of freedom** (needle count N = 60 → torus length π/30, SI length 50 m,
switch-on grid n* = 60; radius-to-length ratio 1/20 → torus radius π/1200,
SI radius 2.5 m). Every other number is a forced consequence, verified by the
closed form and tests.

## 2.4 Atmospheric coupling of the needle field

Code: `lab/stage2/needle_coupling.py`, `lab/stage2/run_needle_coupling.py` ·
Tests: `test_needle_coupling.py` · Protocol:
`lab/stage2/data/stage9_preflight.json` · Methodology:
[`docs/STAGE2_ATMOSPHERIC_COUPLING_RU.md`](docs/STAGE2_ATMOSPHERIC_COUPLING_RU.md)

Divergence-free perturbation builder and injection into the SI atmospheric
branch (the committed preflight records the base commit 550ecd6, domain
6000×6000×3000 m, default grid 48³, spacing 125/125/62.5 m, dimensionless
scale 477.46 m per unit, nominal needle length 50 m and L/D 40). The committed
preflight also states the honest boundary: at the committed spacing a needle
diameter spans ~0.02 cells, so the needle field enters the FV branch as a
constructed perturbation field, not as a resolved geometry.

## 2.5 Vortex grid laboratory (discretization verification)

Code: `lab/stage2/vortex_grid_lab.py` (CLI: `python -m stage2.vortex_grid_lab`)
· Tests: `test_vortex_grid_lab.py` · Protocol:
`lab/stage2/data/stage10_benchmark.json` (N = 16, 32, 64, 128) · Methodology:
[`docs/STAGE2_GRID_LAB_RU.md`](docs/STAGE2_GRID_LAB_RU.md)

Periodic FD2/FD4/Fourier derivative operators, a compatible staggered/MAC
flux projection and the manufactured stretching identity, benchmarked at
N = 16–128. The committed protocol records, for example, the projection
divergence RMS reduction from 6.17 to 1.2e-15 (≈5e15×) at N = 16 and the
advected-harmonic errors per method/mode. Explicit limitation: this verifies
discretization operators on manufactured problems — it is **not** a MAC-AMR
atmospheric solver and does not test real-tornado stability.

## Provenance and naming

The committed protocol files keep their original working-stage names
(`stage7_full_functions.*`, `stage8_lattice.json`, `stage9_needles.*`,
`stage9_needle_derivation.*`, `stage9_preflight.json`,
`stage10_benchmark.json`, `stage8_needle_ensemble.json`) because those files
are immutable experimental records produced by the committed scripts. The
run scripts carry new unified names (`run_full_functions.py`,
`run_lattice.py`, `run_needles.py`, `run_needle_derivation.py`,
`run_needle_ensemble.py`, `run_needle_coupling.py`); the mapping from the
former working-stage names is recorded here and in each brick document.

Reproduce:

```bash
cd lab
PYTHONPATH=. python stage2/run_full_functions.py        # 2.1 protocol
PYTHONPATH=. python stage2/run_lattice.py               # 2.2 protocol
PYTHONPATH=. python stage2/run_needle_ensemble.py       # 2.3a protocol
PYTHONPATH=. python stage2/run_needles.py               # 2.3b protocols
PYTHONPATH=. python stage2/run_needle_derivation.py     # 2.3c protocol
PYTHONPATH=. python stage2/run_needle_coupling.py       # 2.4 protocol
PYTHONPATH=. python -m stage2.vortex_grid_lab --resolutions 16 32 64 128   # 2.5 protocol
PYTHONPATH=. python -m pytest stage2/tests -q           # 72 tests
```

All Stage-2 scripts read their Stage-1 inputs from `lab/data/` (the committed
Stage-6 snapshot) and write their own protocols under `lab/stage2/data/`.
