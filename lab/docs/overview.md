# Extension layer overview (sections 2.1–2.11)

**Status:** all sections implemented, tested and committed with reproducible
protocols.

This is the **one coherent extension layer** of the laboratory: matrix
numerics (2.1), the lattice matrix (2.2), the needle models (2.3), the
needle–atmosphere coupling (2.4), the grid lab (2.5), the tornado
construction set (2.6), the Π-needle stabilizer (2.7), the vortex-core
stability laboratory (2.8), the visualization console (2.9), the lattice
eigenproblem (2.10) and the analytical addendum (2.11). Everything lives
directly in `lab/` (flat modules) with one test suite (`lab/tests/`),
committed protocols (`lab/data/`) and per-brick methodology documents
(`lab/docs/`).

**Scope rule.** No formula is imported from the
literature: every operator, closure and constant is derived from relations
already present in the repository or from algebraic identities of the
committed data. Where a brick is a reduced-order construct (2.3a) or carries
an explicitly documented frozen-coefficient linearisation, that status is
written down in its protocol — not hidden.

## 2.1 Numerics: matrix operators + full derived functions

Code: `lab/operators.py`, `lab/full_functions.py`,
`lab/pipeline.py` (task `full_functions`) · Tests: `test_operators.py` (16),
`test_full_functions.py` · Protocol: `lab/data/stage7_full_functions.{json,npz}`
· Methodology: [`docs/numerics.md`](numerics.md)

The sparse matrix-operator layer of the repository's own grid (adjoint
gradient/divergence pair, Kronecker Neumann Laplacian with a verified discrete
eigenmode, direct Poisson inversion, divergence-free streamfunction
reconstruction) plus the complete derived-function suite (ωz budget with
advection/stretching/tilting, pressure perturbation, helicity, storm-relative
helicity, committed reported convective indices, theta-e lapse, column water).
Computed on the committed Moore-2013 snapshot: ωz-budget residual RMS
**2.0e-20 s⁻²**, circulation-reconstruction divergence RMS **3.4e-18 s⁻¹**,
p′ min **−4856 Pa**, column water **21.60 kg m⁻²**, SRH **288.8 / 123.5 m² s⁻²**
(12/18 UTC), reported MUCAPE **4434.8 / 3316.2 J kg⁻¹**, MUCIN **−42.0 / 0.0
J kg⁻¹**.

## 2.2 Lattice matrix (verified)

Code: `lab/lattice.py` (pipeline task `lattice`) · Tests:
`test_lattice.py` · Protocol: `lab/data/stage8_lattice.json` ·
Methodology: [`docs/lattice.md`](lattice.md)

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

Code: `lab/needle_model.py` (task `needle_ensemble`) ·
Tests: `test_needle_model.py` · Protocol:
`lab/data/stage8_needle_ensemble.json` · Methodology:
[`docs/needle_model.md`](needle_model.md)

Geometric reduced-order model of sub-grid vortex "needles" with three
simultaneously present classes (core / wave / subvortex dominant). Four
committed scenarios; all contain all three classes, only the relative
circulation mix changes.

### 2.3b Needle antenna lattice + aperture ladder

Code: `lab/needles.py` (pipeline task `needles`) · Tests:
`test_needles.py` · Protocols: `lab/data/stage9_needles.{json,npz}`,
`stage9_needle_ladder.{json,npz}` · Methodology:
[`docs/needles.md`](needles.md)

Trilinear aperture weight matrix (weights sum to 1; constants and linear
fields read exactly; disk moments match the continuum disk), trunk
reconstruction to **60 needles with core** (tilt 0.970°, wander max 405.6 m /
mean 251.7 m) and the 24→48→96 aperture-resolution ladder with committed
per-rung verdicts.

### 2.3c Analytic derivation and inevitability audit

Code: `lab/needle_derivation.py` (task `needle_derivation`)
· Tests: `test_needle_derivation.py` · Protocol:
`lab/data/stage9_needle_derivation.{json,npz}` · Methodology:
[`docs/needles.md`](needles.md) (section 7)

Closed-form rebuild of the aperture weight matrix (exact antiderivative of the
sampler's clamped tent weight) and an audit that the two torus constants are
not arbitrary: the committed verdict leaves exactly **two independent design
degrees of freedom** (needle count N = 60 → torus length π/30, SI length 50 m,
switch-on grid n* = 60; radius-to-length ratio 1/20 → torus radius π/1200,
SI radius 2.5 m). Every other number is a forced consequence, verified by the
closed form and tests.

## 2.4 Atmospheric coupling of the needle field

Code: `lab/needle_coupling.py` (task `needle_coupling`) ·
Tests: `test_needle_coupling.py` · Protocol:
`lab/data/stage9_preflight.json` · Methodology:
[`docs/needle_coupling.md`](needle_coupling.md)

Divergence-free perturbation builder and injection into the SI atmospheric
branch (the committed preflight records the base commit 550ecd6, domain
6000×6000×3000 m, default grid 48³, spacing 125/125/62.5 m, dimensionless
scale 477.46 m per unit, nominal needle length 50 m and L/D 40). The committed
preflight also states the honest boundary: at the committed spacing a needle
diameter spans ~0.02 cells, so the needle field enters the FV branch as a
constructed perturbation field, not as a resolved geometry.

## 2.5 Vortex grid laboratory (discretization verification)

Code: `lab/vortex_grid_lab.py` (pipeline task `grid_lab`)
· Tests: `test_vortex_grid_lab.py` · Protocol:
`lab/data/stage10_benchmark.json` (N = 16, 32, 64, 128) · Methodology:
[`docs/grid_lab.md`](grid_lab.md)

Periodic FD2/FD4/Fourier derivative operators, a compatible staggered/MAC
flux projection and the manufactured stretching identity, benchmarked at
N = 16–128. The committed protocol records, for example, the projection
divergence RMS reduction from 6.17 to 1.2e-15 (≈5e15×) at N = 16 and the
advected-harmonic errors per method/mode. Explicit limitation: this verifies
discretization operators on manufactured problems — it is **not** a MAC-AMR
atmospheric solver and does not test real-tornado stability.

## 2.6 Tornado construction set (balanced states + surface driving)

### 2.6a Balanced tornado states on the lattice

Code: `lab/tornado_state.py` (task `tornado_state`) ·
Tests: `test_tornado_state.py` · Protocol:
`lab/data/stage11_tornado_state.json`

The brick *constructs* what 2.1-2.5 diagnose and linearise: a full tornado
state on the repository lattice — barotropic azimuthal design wind,
closed-form gradient-wind pressure deficit, background tracer — balanced
against the repository's own RHS and held by the repository's own
well-balancing trick.  Derived identities are tested to machine precision
(`dp/dr = rho u_theta^2/r`, Stokes circulation `Gamma = 2 pi R u_theta`,
exact core vorticity `2√e·u_max/rc`, with the old PDF `2 u_max/rc` kept
only as a comparison helper); the holding force makes the state an exact
fixed point of the RHS (zero drift over held steps, tested); the linear
growth rates come from the repaired 2.2 matrix at the tornado state
(spectral abscissa ~2e-3 s^-1 at the committed 8^3 configuration).  The
protocol also records the honest finding that the shear-aware Rusanov flux's
numerical viscosity (`nu ~ 0.5 a dx`) dominates the discrete momentum budget
of a resolved vortex — the two face-flux pieces are individually first-order
and largely cancel — so the discrete balance cannot be closed by a pressure
field alone and the holding force is the exact mechanism.

### 2.6b Surface heat flux (convective driving)

Code: `lab/tornado_state.py` (`SurfaceHeatedAtmosphere`) · Tests:
`test_tornado_state.py`

The Fourier closure's bottom-wall value becomes a prescribed surface heat
flux `F` [W m^-2] — a boundary-condition choice of the scenario, not a new
formula.  The rest state heats at exactly `dE/dt = F/dz` and
`dT/dt = F/(rho cv dz)` (tested to 1e-12); `F = 0` is bit-for-bit the parent
solver (tested); the 2.2 conduction Jacobian is unaffected because `F` is
prescribed.

## 2.7 The Π-needle stabilizer antenna

Code: `lab/pi_needles.py` (task `pi_needles`) ·
Tests: `test_pi_needles.py` (13) · Protocol:
`lab/data/stage9_pi_antenna.json` · Methodology:
[`docs/pi_needles.md`](pi_needles.md)

The drag-closure stabilizer for the trunk's neutral Goldstone mode.
Gauge: needle radius Π_a = π/1200 R_c, length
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

## 2.8 Vortex-core stability laboratory

Code: `lab/vortex_core_stability.py` (task `vortex_core`) ·
Tests: `test_vortex_core_stability.py` (7) · Protocols:
`lab/data/stage11_vortex_core.json`,
`stage11_vortex_core_sweep.json` · Methodology:
[`docs/vortex_core.md`](vortex_core.md)

Analytic base vortices (Rankine, Lamb–Oseen) with angular velocity,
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
`npm run selftest` (seven browser self-tests: needles, vortex core, lattice
eigen, analytical invariants, master equation and conjugate operators),
`tsc --noEmit`, headless-browser walkthrough.

A standalone cinematic console for the laboratory physics.  The storm scene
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

## 2.10 The linearized-Euler eigenproblem on the repaired lattice (2.10)

Code: `lab/lattice_eigen.py` (task `lattice_eigen`) ·
Tests: `test_lattice_eigen.py` (6) · Protocol:
`lab/data/stage2_lattice_eigen.json`

The honest next step that the 2.8 scope note declared as roadmap work, now
carried out. The certified 2.2 Jacobian `A(q)` is assembled about the balanced
2.6a tornado state (u_max = 30 m/s, rc = 2.5 dx, Moore sounding) and its
leading eigenpairs are computed with ARPACK (regular mode, shift-invert
fallback at sigma = 1.0; pair residuals ~1e-10). Every eigenvector is labelled
by its dominant azimuthal wavenumber m — a least-squares Fourier fit of the
azimuthal velocity pattern over the design-core annulus rc ≤ r ≤ 2 rc, with
the per-m power share and the fit fraction reported (the labels are
approximate: a Cartesian periodic box does not commute with rotation). At the
committed 8^3 moist configuration the spectral abscissa is
2.0056482933e-3 s^-1 — reproducing the 2.6a `linear_growth_bound` value —
and the ten leading eigenvectors decompose into eight m = 1 (displacement)
and two m = 2 (elliptic) modes at shares 0.81-1.00, with per-m maxima
2.006e-3 and 0.963e-3 s^-1 (no leading eigenvector carries the m = 0 label
at this resolution — reported, not hidden). The resting-background control
(the state the hydrostatic correction balances exactly) supplies the
baseline abscissa 5.4e-13 s^-1: the well-balanced background is
spectrally neutral to machine precision, so the tornado growth is the
vortex's own, not the background's. The 2.8 closure's declared per-m rates are then
confronted with the computed spectrum as a sign-structure test: at the
committed grid all three declared families (m = 0, 1, 2) agree with the
lattice ("both growing"; the m = 0 family stays undecided — no leading
lattice eigenvector carries that label at grid 8 — and the grid-12
refinement resolves an m = 3 family the coarse grid cannot); the protocol
reports the undecided cases instead of hiding them. Magnitudes are deliberately not
compared: the closure is a dimensional phenomenology, the lattice spectrum is
the discrete linearized-Euler answer at this resolution. Status: computed,
repository-original; the limitations (frozen Rusanov dissipation, no
non-normal transients, closed-box configuration) are part of the protocol.

## 2.11 Analytical addendum: exact consequences of 2.7 + 2.8 (`research/analytical_study/`)

Package: `research/analytical_study/` (five Markdown notes, four committed
JSON protocols, seven plots, five reproducible scripts) · Verification:
`app/src/physics/analytical_invariants.selftest.ts` (in `npm run selftest`)
plus script re-runs — at integration time all four protocols reproduced with
**0 value differences at 1e-12 tolerance**.

The package (delivered as `tornado_lab_analytical_study_v4.zip`, integrated
2026-12-23; file hashes in `research/analytical_study/SHA256SUMS.txt`)
derives exact analytical consequences of the committed 2.7/2.8 models and adds
three self-contained theory notes. Highlights, each tied to its committed
protocol:

- **Scale invariance (2.7):** γ/S_θ = (n_θ·C_n/(π·ASPECT))·ln(1+π_L) is
  independent of R_c; the recomputed γ reproduces the certificate exactly
  (diff 0.000e+00), and the e-folds over the Moore event are fixed by the
  total core rotation phase (161.3 turns).
- **Kelvin bands (2.7):** ω₁/S_θ = 2.9700 vs continuum 2.9727; quality factor
  Q₁ ≈ 936.9 — deeply underdamped, the radial needles shift the whole spectrum
  by −γ without restructuring ω_k; Q₁ stays invariant even under a trunk flare
  (Γ = const: γ and ω₁ scale as κ⁻²).
- **C_{n_θ} symmetry (2.7):** the m = 1 and m = 2 angular moments vanish
  identically for any n_θ ≥ 3 (radar invisibility and drag isotropy are exact,
  not numerical); the golden collar step 458/1200 suppresses the coherent
  m = 4 harmonic to 0.0197 (50.9×), m = 8 to 0.1901, m = 12 to 0.0327.
- **Screw thread:** η_lat + η_heave = 2 exactly (trace conservation —
  rewinding the steel into the 3-start helix redistributes, never adds, drag);
  χ = 0.4961 at n_θ = 4 is 99.2% of the geometric maximum (β* = 45°); the
  steel-length identity L_screw = L_needles = π·n_θ·R_c holds to 1.7e-16;
  Frenet–Sérret curvature/torsion, Bragg synchronism n_res = 2.51 between
  Kelvin modes 2 and 3, and the closed-form optimum β* are derived in
  `SCREW_THREAD_THEORY.md`.
- **Rivets / azimuthal fasteners (2.8):** the modal threshold table shows
  ringToM2 = 0.03 moves the dominant growth onto the quadrupole m = 2
  (σ₂ = +0.130 in `needles_rings`), so stabilising it needs
  d₂ ≥ g₀ − ν(k²+4) + ringToM2 = 0.130 — more than twice the hypothetical
  0.06 — the quantitative justification for a separate m ≥ 2 structure class.
- **Vortex breakdown:** static swelling threshold κ_crit = √(γ₀T) ≈ 1.792
  (Γ = const); impulse flares up to κ = 3 keep γT = 2.115 (12.06% survival vs
  100% Goldstone drift, +49.5% final offset) — an honest 1-D quasi-static
  closure, as declared.
- **Burgers–Rott bridge:** `lamb_oseen` is the exact steady Navier–Stokes
  solution with stretching; the true velocity peak sits at 1.1209·R₀ with
  V_peak = 1.0096·V₀ (an honest correction to the normalization reading), and
  the d(R²)/dt = 4ν − α(t)R² ODE reproduces the flare swelling (max
  κ = 1.7973 at the 100% stretching drop, against the static 1.792).
- **Non-normal (m=0, m=2) coupling:** with an honest off-diagonal c₀₂, even a
  fully stable pair (σ₀ = −0.05, σ₂ = −0.02) shows a transient quadrupole
  flash a₂^max ≈ 0.326 at t ≈ 30.5 s — the additive ringToM2 of the current
  closure hides this transient.

Status: an analytical layer over the committed reduced-order models; the
notes declare their own limitations (C_n = 1 closure, R_c couplet proxy,
phenomenological 2.8 operator, 1-D flare model) and do not replace 3-D
LES/DNS. The browser selftest asserts the invariant block (scale invariance,
Q₁ band, golden-step suppression, screw trace law, flare invariance) from the
same formulas the panels render.

## 2.12 Two-cylinder corkscrew deepening (unified principle)

Code: `lab/two_cylinder.py` · Tests: `test_two_cylinder.py` (21) ·
Protocol: `lab/data/stage13_two_cylinder_corkscrew.json` ·
Methodology: [`docs/two_cylinder.md`](two_cylinder.md) ·
Derivation: `research/two_cylinder_tornado/CORKSCREW_DEEPENING.md`

The two-cylinder construction (research package, straight lateral cutter) is
deepened into a **corkscrew**: the lateral axis winds around the trunk as a
conical helix, and the whole construction is assembled into **one closed
dynamical principle** — five objects (field, axes, cores, phase, envelope)
that master-equation letters 𝓣₂/𝓦/𝓚/𝓗 now cover. Step closure k_h = 2/(H·tanα)
is derived from the committed screw-thread optimum β* = 45°; closed forms
χ(z) = 2Hz/(4z²+H²), cotβ(z) = 2z/H (linear swirl→lift conversion, parity at
mid-height), Frenet–Sérret curvature/torsion of the conical helix (SymPy-
confirmed), helix length 1788.13 m vs 1218.51 m straight, Bragg synchronism
n_res = 3.6105 between Kelvin modes 3 and 4. The parent package's measured
φ-ladder self-similarity and wobble periods (23.93 → 38.71 → 62.64 s) are
reproduced as analytic identities; Ω_p = 0.2626056561016273 rad/s matches the
parent protocol exactly. The RK4 particle environment is deliberately not
reproduced: every former run-measured metric is now a closed-form identity
(17 checks, all_ok). The RK4-based particle similarity percentages of the
parent package remain its own claim, not extended here.

## Protocol file names

The committed protocol files keep their original names
(`stage7_full_functions.*`, `stage8_lattice.json`, `stage9_needles.*`,
`stage9_needle_derivation.*`, `stage9_preflight.json`,
`stage10_benchmark.json`, `stage8_needle_ensemble.json`) because those files
are immutable experimental records produced by the committed pipeline
(`lab/pipeline.py`, one task per protocol; see `--list`).

Reproduce (from the repository root; full list — `python -m lab.pipeline --list`):

```bash
python -m lab.pipeline                       # every protocol in one continuous flow
python -m lab.pipeline --only full_functions,needle_ensemble   # 2.1, 2.3a
python -m lab.pipeline --only lattice        # 2.2 protocol
python -m lab.pipeline --only needles        # 2.3b protocols
python -m lab.pipeline --only needle_derivation               # 2.3c protocol
python -m lab.pipeline --only needle_coupling                 # 2.4 protocol
python -m lab.pipeline --only grid_lab                        # 2.5 protocol
python -m lab.pipeline --only tornado_state                   # 2.6 protocol
python -m lab.pipeline --only pi_needles                      # 2.7 protocol
python -m lab.pipeline --only vortex_core                     # 2.8 protocols
python -m lab.pipeline --only lattice_eigen                   # 2.10 protocol
cd lab && PYTHONPATH=. python -m pytest tests -q              # full lab suite
```

The 2.11 analytical addendum lives outside `lab/` by design (it is an
independent research package over the committed models, not a repository brick
with its own solver); reproduce it in place:

```bash
cd research/analytical_study
python3 scripts/full_analysis.py            # core protocol (data/analytical_study_results.json)
python3 scripts/generate_plots.py           # plots 01-05
python3 scripts/deep_analysis.py            # Burgers-Rott bridge + non-normal modes
python3 scripts/screw_thread_analysis.py    # screw geometry + plot 06
python3 scripts/b_correction_analysis.py    # b = 1/(4π+2√3) + plot 07
```

and the invariant block in the browser: `cd app && npm run selftest`.

All scripts read their inputs from `lab/data/` (the committed Moore-2013
snapshot) and write their own protocols under `lab/data/`.
