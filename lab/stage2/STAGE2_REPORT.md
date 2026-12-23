# Stage 2 — Extensions report (unified)

**Date:** 2026-12-23 · **Status:** all six sections implemented, tested and
committed with reproducible protocols · **Parent system:** Stage 1 core
(`lab/STAGE1_CORE.md`)

Stage 2 turns the formerly separate working stages (Stage 7 numerics, Stage 8
lattice + mixed needles, Stage 9 needles/derivation/coupling, Stage 10 vortex
grid lab) into **one coherent extension layer** on top of the Stage-1 core.
Everything lives in `lab/stage2/`, is imported as the `stage2.*` package, and
ships its own test suite (`lab/stage2/tests/`, 106 tests), committed protocols
(`lab/stage2/data/`) and per-brick methodology documents (`lab/stage2/docs/`).

**Scope rule (inherited from Stage 1).** No formula is imported from the
literature: every operator, closure and constant is derived from relations
already present in the repository or from algebraic identities of the
committed data. Where a brick is a reduced-order construct (2.3a) or carries
an explicitly documented frozen-coefficient linearisation, that status is
written down in its protocol — not hidden.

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

## 2.2 Lattice matrix (verified)

Code: `lab/stage2/lattice.py`, `lab/stage2/run_lattice.py` · Tests:
`test_lattice.py` · Protocol: `lab/stage2/data/stage8_lattice.json` ·
Methodology: [`docs/STAGE2_LATTICE.md`](docs/STAGE2_LATTICE.md)

The lattice matrix of the repository's own discrete scheme — per-brick
Jacobians assembled into one operator on the 8³ reference grid (3072×3072,
161,776 nonzeros, assembly 0.09 s). Verified blocks: shear-aware Rusanov face
Jacobian, Neumann-wall and wall-pressure rows, viscous momentum/shear/work
bricks with the primitive-velocity chain rule, Fourier-conduction block,
gravity energy coupling, Coriolis skew and moisture-advection rows with their
cross couplings. The 2026-12-23 energy-row repair fixed the wrap-face double
counting, the wall brick (adjacent-cell pressure, not vertical velocity), a
row/column shift in the viscous blocks and several missing `1/rho` chain-rule
terms; the directional check against the solver RHS improved from the
superseded 0.393 to **5.7e-8 relative** — the residual noise floor of the
double-precision central difference itself, verified direction- and
viscosity-scale-independent (mu = 1e-30…1e8).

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

## 2.6 Tornado construction set (balanced states + surface driving)

### 2.6a Balanced tornado states on the lattice

Code: `lab/stage2/tornado_state.py`, `lab/stage2/run_tornado_state.py` ·
Tests: `test_tornado_state.py` · Protocol:
`lab/stage2/data/stage11_tornado_state.json`

The brick *constructs* what 2.1-2.5 diagnose and linearise: a full tornado
state on the repository lattice — barotropic azimuthal design wind,
closed-form gradient-wind pressure deficit, background tracer — balanced
against the repository's own RHS and held by the repository's own
well-balancing trick.  Derived identities are tested to machine precision
(`dp/dr = rho u_theta^2/r`, Stokes circulation `Gamma = 2 pi R u_theta`,
core vorticity `2 u_max/rc`); the holding force makes the state an exact
fixed point of the RHS (zero drift over held steps, tested); the linear
growth rates come from the repaired 2.2 matrix at the tornado state
(spectral abscissa ~2e-3 s^-1 at the committed 8^3 configuration).  The
protocol also records the honest finding that the shear-aware Rusanov flux's
numerical viscosity (`nu ~ 0.5 a dx`) dominates the discrete momentum budget
of a resolved vortex — the two face-flux pieces are individually first-order
and largely cancel — so the discrete balance cannot be closed by a pressure
field alone and the holding force is the exact mechanism.

### 2.6b Surface heat flux (convective driving)

Code: `lab/stage2/tornado_state.py` (`SurfaceHeatedAtmosphere`) · Tests:
`test_tornado_state.py`

The Fourier closure's bottom-wall value becomes a prescribed surface heat
flux `F` [W m^-2] — a boundary-condition choice of the scenario, not a new
formula.  The rest state heats at exactly `dE/dt = F/dz` and
`dT/dt = F/(rho cv dz)` (tested to 1e-12); `F = 0` is bit-for-bit the parent
solver (tested); the 2.2 conduction Jacobian is unaffected because `F` is
prescribed.

## 2.7 The Π-needle stabilizer antenna (owner's Grok-workspace drop-in)

Code: `lab/stage2/pi_needles.py`, `lab/stage2/run_pi_needles.py` ·
Tests: `test_pi_needles.py` (13) · Protocol:
`lab/stage2/data/stage9_pi_antenna.json` · Methodology:
[`docs/STAGE2_PI_NEEDLES_RU.md`](docs/STAGE2_PI_NEEDLES_RU.md)

The drag-closure stabilizer for the trunk's neutral Goldstone mode, integrated
verbatim from the owner's Grok-workspace Stage-9 drop-in (its `needles.py` is
byte-identical to the copy preserved in the Stage-11 provenance record; the
module was renamed `pi_needles` here because section 2.3b already owns
`stage2/needles.py`).  Gauge: needle radius Π_a = π/1200 R_c, length
Π_ℓ = π/30 R_c, 30 stations over the trunk height π R_c, golden collar step
458/1200.  Verified identities: the station antenna tensor equals (n_θ/2)·I
(isotropic stabilizer) for every tested placement; the first angular moment is
zero (the antenna is invisible to the radar comparisons P1/P2/P5); the net
station force equals the linear law **exactly** under the no-reversal condition
for n_θ ≥ 4 — the sampled quadratic term reduces to w² (harmonics 0 and 2 only),
which after the ê_θ multiplication leaves harmonics 1 and 3, and both cancel on
a symmetric station; n_θ = 3 aliases harmonic 3 and errs by 12.2% at the
committed surface wind.  The stabilization rate γ = n_θ C_n V Π_a ln(1+Π_ℓ)/(π R Π_ℓ)
is density-free and reproduces drag/mass to 2.2e-16; at the Moore couplet anchor
(R_c = 53.686 m, V = 23.25 m/s, n_θ = 4) γ = **1.373e-3 s⁻¹**, τ = 728.4 s,
survival over the 2340 s event 4.03%.  The trunk matrix −γI + skew-Kelvin block
has every eigenvalue at real part exactly −γ (verified against the closed-form
cosine Neumann Laplacian to 1e-8; the γ = 0 block is skew, so no real quadratic
form grows).  Status: experimental, repository-original; C_n = 1 is a declared
closure, R_c a couplet proxy, P4 stays open.

## 2.8 Vortex-core stability laboratory (owner's Stage-11 package)

Code: `lab/stage2/vortex_core_stability.py`, `lab/stage2/run_vortex_core.py` ·
Tests: `test_vortex_core_stability.py` (7) · Protocols:
`lab/stage2/data/stage11_vortex_core.json`,
`stage11_vortex_core_sweep.json` · Methodology:
[`docs/STAGE2_VORTEX_CORE.md`](docs/STAGE2_VORTEX_CORE.md)

Integrated verbatim from the owner's `tornado-lab-stage11-vortex-core-stability`
package.  Analytic base vortices (Rankine, Lamb–Oseen) with angular velocity,
axial vorticity ζ = (1/r) d(r Vθ)/dr and the Rayleigh discriminant Φ = 2Ωζ:
both committed profiles show Φ ≥ 0 over the swept radius (min 0 and 5.56e-12
respectively) — the classical local centrifugal-stability sign, explicitly
documented as **not** a complete stability proof.  Fourier cross-section modes
R(θ,z) = R0 + Σ A_m cos(mθ+kz) + B_m sin(mθ+kz) with the m = 0 (breathing),
m = 1 (displacement/helical), m = 2 (elliptic) families as geometric labels.
The declared reduced-order closure σ_m = g0 − ν(k²+m²) − d_m + cross_m is run
over five scenarios (control → all hypothetical structures): max growth drops
from +0.148 to +0.070, and the reproducible common-damping sweep covers
d ∈ [0, 0.25].  The scope note is part of the protocol: the structure
coefficients are hypotheses, not derived forces; this is not DNS and not a
Navier–Stokes eigenvalue solver — the honest next step (the linearized-Euler
eigenproblem on the repaired 2.2 discretization) is roadmap work.

## 2.9 Visualization console (`app/`)

Code: `app/` (Vite + React + three.js, TypeScript strict) · Verification:
`npm run selftest` (two cross-language twins), `tsc --noEmit`,
headless-browser walkthrough.

A standalone cinematic console for the Stage-2 physics.  The storm scene
(funnel shell + emissive core + mist sheath, cloud deck and wall cloud, dust
sheath and tumbling debris on the Rankine rotation profile, shear-tilted rain,
lightning scheduler with bloom spikes, chase camera) is procedural — the funnel
is a GLSL port of the official three.js *vfx tornado* example technique
(MIT), the bundled perlin tile is `examples/textures/noises/perlin` from the
same MIT repository.  The physics is **not** decorative: the needle antenna,
the Moore track ruler and the ghost/live trunk drift are drawn from
`src/physics/needles.ts`, a byte-faithful browser twin of section 2.7 whose
selftest reproduces the Python certificate γ = 1.3728838912813e-3 to 1e-9;
`src/physics/vortex_core.ts` is the twin of section 2.8 and its selftest
re-parses the committed protocol `stage11_vortex_core.json` and asserts every
per-mode growth rate to 1e-12.  The scene moves the live trunk by the certified
decay law and the ghost by the Goldstone drift; radar mode hides the steel
(first angular moment zero) and switches to a nadir view.  Numbers shown in the
UI are computed in the browser from the same formulas — the panels never read
magic constants.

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
PYTHONPATH=. python stage2/run_tornado_state.py         # 2.6 protocol
PYTHONPATH=. python stage2/run_pi_needles.py            # 2.7 protocol
PYTHONPATH=. python stage2/run_vortex_core.py           # 2.8 protocols
PYTHONPATH=. python -m pytest stage2/tests -q           # 106 tests
```

All Stage-2 scripts read their Stage-1 inputs from `lab/data/` (the committed
Stage-6 snapshot) and write their own protocols under `lab/stage2/data/`.
