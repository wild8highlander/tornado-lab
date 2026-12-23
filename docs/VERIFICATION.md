# Верификация лаборатории — сводный отчёт

Сводка контролируемых проверок ядра и сопряжения с наблюдениями: допущения,
проверки, результаты и ограничения каждой кампании — одним непрерывным
документом. Тела глав сохранены дословно как экспериментальные записи;
пути к коду приведены к текущей плоской структуре `lab/`.


## 1. Спектральное ядро: консервативная сжимаемая ветка

### What was implemented

A new `compressible.py` branch was added without replacing the archive's
original incompressible solver, Boussinesq extension, or LES implementation.
It reuses the existing Phi-Gyre-derived velocity initialization (including the
existing parameterized radial-inflow and updraft initial perturbations).

The evolved conservative state is

`q = (rho, rho*u_x, rho*u_y, rho*u_z, rho*E)`.

The model advances the periodic conservative mass, momentum, and total-energy
equations. Pressure and temperature are recovered using a calorically perfect
ideal-gas closure:

`p = (gamma - 1) * (rho*E - 0.5*rho*|u|^2)`

`T = p / (rho*R)`

The module includes Newtonian deviatoric viscous stress, Fourier heat
conduction, gravity acting on density departures in a uniformly accelerating
frame, and optional constant-coefficient Smagorinsky SGS stress/heat flux.
Products and fluxes are dealiased using the archive's spectral mask. Time
integration uses the archive-compatible explicit Heun/RK2 pattern.

### Reproducibility

From `tornado-lab/` run:

```bash
PYTHONPATH=. python -m pytest -q
PYTHONPATH=. python compressible.py --grid 16 --dt 2e-4 --steps 10 \
  --output data/compressible_stage3_run.json \
  --fields data/compressible_stage3_fields.npz
```

```bash
python -m lab.pipeline --only compressible_studies      # из корня репозитория
```

The recorded suite result is **22 passed**. The experiment outputs are stored
in `data/compressible_stage3_studies.json`, `data/compressible_resolution.csv`,
`data/compressible_timestep.csv`, and `data/compressible_stage3_fields.npz`.

### Recorded numerical checks

All values below are dimensionless and belong only to the specified short
periodic-box experiments.

### DNS/LES pair

Grid 16, `Re=400`, `Pr=0.71`, `gamma=1.4`, `dt=2e-4`, final time `0.002`.
The two runs' initial conservative states have an L-infinity difference of
exactly `0.0` in the stored floating-point arrays. Only the SGS switch differs.

| Metric | No-SGS branch | Smagorinsky LES |
|---|---:|---:|
| Kinetic energy | 0.515936439876 | 0.515908771775 |
| Enstrophy | 1.187929786654 | 1.187714750602 |
| Viscous + SGS stress dissipation diagnostic | 0.005939963501 | 0.019769004105 |
| Mean SGS dynamic viscosity | 0 | 0.002835391766 |

“No-SGS” is called DNS branch in the experiment script, but the grid has not
been shown to resolve all relevant scales. It is therefore not a validated DNS
of a tornado.

### Resolution sensitivity

Same dimensionless setup and final time `0.002`, no SGS:

| N | Enstrophy | Maximum vorticity |
|---:|---:|---:|
| 8 | 0.9150171994 | 7.5477229 |
| 16 | 1.1879297867 | 12.2007088 |
| 24 | 1.3398568598 | 16.8749994 |
| 32 | 1.4232781022 | 18.3361831 |

Enstrophy and peak vorticity continue to rise with resolution. Spatial
convergence is **not demonstrated**; the current grids are insufficient to
support a convergence claim.

### Time-step sensitivity

Grid 16, final time `0.002`, no SGS:

| dt | Kinetic energy | Enstrophy |
|---:|---:|---:|
| 2e-4 | 0.515936439876199 | 1.1879297866538576 |
| 1e-4 | 0.515936439876374 | 1.1879297868140979 |
| 5e-5 | 0.515936439875795 | 1.1879297868807241 |

These selected bulk metrics are nearly unchanged under this timestep refinement
for this short integration. This is a timestep-sensitivity check, not a formal
order verification or proof of accuracy for a real atmospheric event.

### Conservation and state checks

The tests verify positive density, pressure and temperature for the test
cases; uniform initial ideal-gas pressure; mass conservation in the periodic
box; total-energy conservation when gravity is disabled; identical DNS/LES
initial states; and evolution of the density field. In the stored short run,
mean density is `1.0` to floating-point precision.

### Explicit limitations

1. The domain is dimensionless and periodic. It has no ground, open lateral
   boundaries, environmental inflow boundary, or storm translation.
2. Radial inflow and updraft are inherited initial-condition perturbations;
   there is no sustained open-boundary atmospheric inflow model.
3. The periodic density modulation is an idealized unstable convection test,
   not a hydrostatic sounding or observed atmospheric thermodynamic profile.
4. Gravity is represented as a density-departure force in an accelerating
   reference frame. This is not a complete hydrostatic atmospheric setup.
5. Transport coefficients and SGS constants are model parameters, not
   calibrated measurements.
6. The archive contains no observed tornado wind, pressure, temperature, or
   density profiles. Empirical calibration and event reconstruction remain
   unavailable from archive data alone.
7. Spatial convergence is not achieved. Further work needs larger grids,
   resolution-aware comparisons, stability studies, and ideally a domain and
   boundary formulation appropriate to an atmospheric storm.


## 2. Атмосферная геометрия и SI-прототип конечного объёма

### Scope and provenance

This stage adds a separate finite-volume solver in `atmospheric_fv.py`. The
previous `solver.py`, `boussinesq.py`, and periodic `compressible.py` remain
unchanged. The new solver reuses the archive's Boussinesq/Phi-Gyre initial
velocity field at 32^3, interpolates it to the selected physical mesh, scales
velocity by an explicitly assumed `velocity_scale_ms`, and tapers it to the
outer boundaries.

No observed tornado wind profiles, thermodynamic soundings, or other external
measurement files were present in the supplied archive. No empirical fitting
or calibration was performed. The atmospheric reference state below is a
configurable modelling assumption, not an observation.

> **Note (post-integration).** This report describes the state at Stage-4
> time, when the archive contained no observations. The reorganized
> repository now ships the observed Moore 2013 corpus under `empirical/`
> (two OUN soundings for 12 and 18 UTC, one KTLX Level II volume, SPC/NCEI
> tracks). Using it for initialization and verification is specified in
> `docs/ROADMAP.md` (milestones R1–R3); the report text below is preserved
> for provenance and is not retro-edited.

### Physical domain and units

Default domain: 6000 m × 6000 m × 3000 m. The grid is Cartesian and cell
centred. For 48^3, spacing is 125 m × 125 m × 62.5 m. For 64^3, spacing is
93.75 m × 93.75 m × 46.875 m.

The default reference atmosphere is isothermal and hydrostatic:

- surface pressure: 101325 Pa
- temperature: 288.15 K
- ideal-gas constant: 287.05 J kg^-1 K^-1
- gravity: 9.80665 m s^-2
- `p(z) = p_surface * exp(-g*z/(R*T))`
- `rho(z) = p(z)/(R*T)`

These are explicit defaults, not an archived sounding. The archive's
nondimensional seed coordinates are mapped linearly to the physical domain;
its velocity is multiplied by `velocity_scale_ms` (25 m/s by default). The
compressible evolution itself is performed directly in SI units.

### Numerical formulation

- Conserved variables: `(rho, rho*u, rho*E)`.
- Calorically perfect ideal-gas closure.
- Explicit finite-volume Rusanov fluxes for the inviscid terms.
- Molecular viscous stress and Fourier heat conduction.
- Optional Smagorinsky eddy-viscosity LES addition.
- Gravity source with a discrete hydrostatic reference-state correction.
- Time step selected from advective/acoustic CFL and explicit diffusion limits.

Boundary treatment:

- lower boundary: impermeable wall using mirrored velocity in the inviscid
  flux; viscous wall-gradient treatment is approximate;
- lateral boundaries: fixed hydrostatic ambient reservoir;
- upper boundary: fixed hydrostatic ambient reservoir.

These are simple open-reservoir approximations, not characteristic
non-reflecting boundaries. The Rusanov method is low-order and diffusive.

### Reproducible checks

Run from `tornado-lab/`:

```bash
PYTHONPATH=. python -m pytest tests -q
```

```bash
python -m lab.pipeline --only atmospheric_studies       # из корня репозитория
```

The test suite reports 29 passing tests, including the new Stage 4 tests.
The resting hydrostatic reference state has a discrete RHS infinity norm of
`3.43e-20` in the 12^3 well-balanced check.

The 48^3 and 64^3 resolution runs use the same physical time step (0.012 s)
and two steps (0.024 s final time). Results are in
`data/stage4_studies.json`; the 64^3 fields are in
`data/stage4_atmospheric_64_fields.npz`.

| Metric | 48^3 | 64^3 |
|---|---:|---:|
| Last-step CFL estimate | 0.1430 | 0.1908 |
| Relative total-mass change | -2.55e-7 | -2.24e-7 |
| Maximum vorticity (s^-1) | 0.28825 | 0.29874 |
| Enstrophy (s^-2) | 5.45815e-4 | 5.83213e-4 |
| RMS divergence (s^-1) | 0.004135 | 0.004338 |

Enstrophy differs by about 6.85% between 48^3 and 64^3 at this short time.
Therefore spatial convergence is **not established**. The two grids are a
resolution-sensitivity experiment only.

DNS/no-SGS and LES runs at 48^3 start from bitwise-identical conservative
states. After 0.024 s, the LES run has slightly lower kinetic energy and
vorticity measures. This is a code-path comparison, not evidence that the
chosen Smagorinsky coefficient is calibrated to tornado turbulence.

### Remaining limitations

1. No empirical calibration: archived observational profiles are absent.
2. No characteristic non-reflecting boundary conditions or realistic inflow
   forcing; ambient reservoir boundaries can reflect waves.
3. No terrain, surface roughness model, Coriolis force, moisture, latent heat,
   radiation, or cloud microphysics.
4. Hydrostatic base state is discretely balanced, but the full nonlinear
   system has only a short integration test here.
5. No formal spatial-order study or grid-convergence index; 48^3 vs 64^3 is
   insufficient and the low-order Rusanov flux is diffusive.
6. DNS is not demonstrated to resolve all turbulent scales; LES is an
   uncalibrated closure.
7. The Phi-Gyre seed is a modelling initial condition from the archive, not
   an observationally established tornado structure.

This stage is a reproducible SI atmospheric-domain prototype, not a validated
real-tornado simulation or forecast. The staged path from this prototype to a
sounding-initialized, radar-anchored simulation of the Moore 2013 vortex is
specified in `docs/ROADMAP.md` (Stage 6).


## 3. Атмосферная динамика: контролируемые проверки

### Scope

Stage 5 extends the separate SI finite-volume solver in `atmospheric_fv.py`.
It does not replace the earlier periodic spectral, Boussinesq, or compressible
models. The reference atmosphere and Phi-Gyre-derived initial condition remain
modelling assumptions, not observations.

### 1. Open boundaries: linearized characteristic treatment

Lateral and upper boundaries now optionally construct a ghost state from the
linearized normal acoustic characteristics around the hydrostatic ambient
state. The outgoing characteristic is extrapolated from the adjacent cell;
the incoming characteristic is set to its ambient value. Entropy and
 tangential velocity perturbations are copied. Set
`characteristic_boundaries: false` to use the previous fixed-reservoir ghost
state for comparison.

This is a linearized Euler/acoustic boundary approximation. It is **not** a
fully nonlinear Navier–Stokes characteristic boundary (NSCBC), and the short
matched run is not a measured reflection-coefficient experiment. The
algebraic test checks the incoming characteristic of the constructed ghost
state, not the propagation and reflection of a finite-amplitude wave.

### 2. Lower-wall interaction

The lower boundary remains impermeable and no-slip. At the wall face, the
first-cell tangential shear is now estimated using the wall-to-cell-centre
distance `dz/2`, giving `tau_tz = 2*mu*u_t/dz`. The lower conductive heat flux
is set to zero (adiabatic wall). This is more explicit than extrapolating the
interior face stress, but it is still a flat, smooth-wall model: no roughness,
terrain, wall functions, or resolved surface-layer similarity profile is
included.

### 3. Dynamically evolving radial flow

No new radial body force or prescribed time-dependent inflow was added.
Radial velocity is computed from the horizontal velocity field relative to
the horizontal domain centre. A negative mean radial velocity indicates
inward motion in this coordinate convention. The diagnostic distinguishes
flow that evolves under the momentum equations from a separately imposed
radial forcing, but the initial Phi-Gyre seed itself already contains a
configured radial-inflow component. Therefore this is not yet evidence that
a tornado-like inflow self-organizes from an initially neutral atmosphere.

### 4. Vortex stretching and convection diagnostics

The solver now reports the mean vertical-vorticity stretching contribution
`omega_x*d(w)/dx + omega_y*d(w)/dy + omega_z*d(w)/dz`, the covariance of
vertical velocity and temperature anomaly, and temperature-anomaly RMS.
These quantities can help track coupling during later integrations. They do
not establish causality or a validated tornado intensification mechanism.

### Reproducibility

From `tornado-lab/` run:

```bash
PYTHONPATH=. python -m pytest tests -q
```

```bash
python -m lab.pipeline --only dynamics_studies          # из корня репозитория
```

Results are written to `data/stage5_studies.json`; the 48³ state is exported
to `data/stage5_atmospheric_48_fields.npz`. The boundary comparison uses
matched 24³ runs, four steps, and `dt=0.01 s`; the larger-grid smoke run uses
48³, two steps, and `dt=0.012 s`.

### Validation limits

A lower reflection coefficient has not yet been demonstrated with a traveling
acoustic pulse and a separated incident/reflected-wave measurement. The wall
stress is unit-tested but has not been validated against a canonical turbulent
boundary-layer benchmark. The current initial condition is not neutral, so
emergent radial inflow cannot yet be isolated from seed-imposed inflow. A
controlled convection/stretching experiment and longer integrations remain
necessary. No empirical tornado reconstruction or forecast is claimed.


## 4. Валидационная кампания I: акустический импульс, пристеночный сдвиг, радиальный покой

This report records three targeted checks on the existing finite-volume prototype. These are numerical method checks, not empirical tornado validation.

### 1. Acoustic pulse and boundary comparison

A right-going Gaussian plane acoustic pulse was initialized with the linear acoustic relation `u_x = p'/(rho0*c0)`. Matched runs used a `48 x 8 x 8` grid, `dt=0.025 s`, 800 steps, and the same initial pulse. A probe at `x=1437.5 m` recorded right- and left-going linear acoustic characteristic amplitudes. The reported diagnostic is the peak reflected-to-incident characteristic amplitude ratio, using fixed time windows.

| Boundary treatment | Incident peak (m/s) | Reflected peak (m/s) | Peak ratio |
|---|---:|---:|---:|
| Fixed ambient reservoir | 1.22216 | 0.103875 | 0.08499 |
| Linearized characteristic | 1.35608 | 0.158916 | 0.11719 |

**Result:** in this particular discretization and measurement window, the characteristic treatment did **not** reduce the measured reflected amplitude; its ratio was larger. Therefore Stage 5 cannot claim improved non-reflecting performance. The difference may include numerical dispersion, boundary/ghost-state effects, and imperfect separation by fixed windows. The diagnostic is a single-probe pulse comparison, not a broadband or grid-converged reflection coefficient. This is a negative/ inconclusive result that should guide a boundary-condition revision rather than be hidden.

### 2. Lower-wall stress reconstruction

An analytic linear Couette profile was prescribed, `u(z)=U z/H`, with `U=2 m/s`, `H=1000 m`, and the model's molecular dynamic viscosity `mu=1.81e-5 Pa s`. The analytic wall shear is `tau_w=mu U/H=3.62e-8 Pa`. The wall-face reconstruction returned `3.620000000000001e-8 Pa`, relative error `3.66e-16`.

**Scope:** this checks the wall-face stress formula on an imposed analytic profile. It is not a steady Couette-flow solution of the PDE because the solver's upper boundary is open rather than a moving lid. A true flow benchmark needs a moving-lid boundary or an equivalent body-force/periodic formulation and a mesh-convergence study.

### 3. Zero-initial-radial-velocity experiment

A `24 x 24 x 12` case was initialized with exactly zero radial velocity (maximum roundoff residual `8.9e-16 m/s`) and zero vertical velocity. The horizontal velocity was purely azimuthal, with peak `4.85 m/s`. A Gaussian low-pressure core was also prescribed, with peak deficit `588.54 Pa`. After 12 steps at `dt=0.02 s` (`t=0.24 s`), mean radial velocity in the annulus `250 < r < 2200 m` was `-0.05430 m/s`.

**Interpretation:** radial motion develops from a zero-radial-velocity initial state. However, the initial pressure deficit already supplies an inward pressure-gradient force. This does **not** demonstrate spontaneous inflow from a horizontally neutral atmosphere, nor vortex-only self-organization. A next discriminating experiment should separately compare (a) swirl only with pressure in radial balance, (b) pressure deficit only, and (c) both together, with matched initial thermodynamic states.

### Reproduction

From `tornado-lab/`:

```bash
python -m lab.pipeline --only validation1               # из корня репозитория
PYTHONPATH=. python -m pytest tests -q
```

The machine-readable output is `data/stage5_validation.json`.

### Conclusions and unresolved work

- The current characteristic boundary implementation fails to show lower reflection in this controlled test. Revise its numerical boundary flux/characteristic reconstruction and repeat the pulse test at multiple resolutions and amplitudes.
- The wall shear reconstruction matches the imposed linear profile, but a full wall-bounded flow benchmark remains outstanding.
- Radial flow appears from zero initial radial velocity, but the seeded pressure deficit is a direct cause. The mechanism must be isolated with factorial initial-condition controls.
- All reference-state and vortex parameters remain idealized assumptions, not observationally calibrated values.


## 5. Валидационная кампания II: акустические границы, подвижная крышка Куэтта, радиальный форсинг

### Summary

This validation round replaces three weak checks from Validation 1 with
controlled numerical benchmarks. It modifies the finite-volume solver and
keeps the earlier spectral, Boussinesq, LES, and compressible branches intact.
No observational tornado data or empirical calibration are used.

### 1. Acoustic open-boundary test

A right-going Gaussian plane acoustic pulse was propagated in the x direction.
The study spans 48 and 96 cells in x, initial velocity amplitudes 0.25 and
1.0 m/s, probes near 500 m and 1500 m, and both fixed-reservoir and linearized
characteristic boundary treatments. Both probes are sampled in each run.
Incident and reflected components are separated using the linear acoustic
invariants `u_x +/- p'/(rho0*c0)` and distinct predicted arrival windows.

The characteristic boundary did **not** reduce the measured reflection ratio.
Across the eight paired comparisons its ratio was slightly larger than the
fixed-reservoir result, by approximately 0.066–0.361% relative. The difference
is small, so the defensible conclusion is that this test found no measurable
advantage for the current characteristic ghost-state construction. It does
not establish a universal ranking: the estimate is narrowband, uses one pulse,
and remains affected by numerical dispersion, pulse broadening, stratification,
and the chosen measurement windows.

Full case-level values are in `data/stage5_validation2.json` and the individual
`data/acoustic_*.json` files.

### 2. Moving-wall Couette benchmark

The upper boundary now supports `top_boundary: "moving_wall"` and
`top_wall_velocity_ms`. Ghost velocities are reflected about the prescribed
wall velocity, the wall-normal velocity is reflected about zero, and explicit
wall-face tangential stresses are applied at both horizontal walls. A
`periodic_horizontal` option is used for the canonical planar-flow benchmark,
so lateral open-boundary effects do not contaminate the shear solution.

The inviscid wall flux is explicitly impermeable: zero mass, tangential
momentum, and energy transport, with pressure retained in the wall-normal
momentum flux. This prevents generic Rusanov jump dissipation from acting as
an artificial wall shear. Viscous work `u dot tau` is included in the total-energy
flux, including mechanical power supplied by the moving lid; conductive heat
flux is zero at both impermeable walls in the moving-wall benchmark. The Rusanov flux was also made shear-aware: the
scalar acoustic dissipation is not applied to tangential momentum jumps,
which are linearly-degenerate shear/contact waves. This is still a low-order
approximate flux, not a full HLLC or Roe solver.

The unsteady Couette benchmark starts from rest, with a stationary lower wall
and moving upper wall. It is compared against the analytical unsteady Stokes
solution at `t=0.1 s`. A low-pressure ideal gas (`p_surface=1 Pa`) is used to
make viscous diffusion computationally resolvable under the solver's acoustic
CFL restriction. This is a mathematical numerical-method benchmark, not an
ambient atmospheric boundary-layer case.

| Nz | Relative L2 profile error | Bottom shear relative error | Top shear relative error |
|---:|---:|---:|---:|
| 16 | 1.9293e-3 | 2.1591e-3 | 6.7034e-4 |
| 32 | 5.2027e-4 | 5.7087e-4 | 1.6567e-4 |

The observed refinement orders from these two grids are approximately 1.89
for profile error, 1.92 for bottom shear, and 2.02 for top shear. This is
consistent with near-second-order convergence for this smooth benchmark over
these two resolutions; it is not a general convergence proof for the full
atmospheric flow solver.

### 3. Radial-flow controls

Three initial states were run on the same 24 x 24 x 12 grid for 0.24 s. All
have zero initial radial velocity. The controls are:

- `vortex_only`: azimuthal vortex, no imposed pressure deficit;
- `pressure_only`: central pressure deficit, no initial swirl;
- `vortex_plus_pressure`: both initial structures.

The annular mean radial velocity changed as follows:

| Case | Initial (m/s) | Final (m/s) |
|---|---:|---:|
| Vortex only | approximately 0 | +0.002362 |
| Pressure only | 0 | -0.056766 |
| Vortex + pressure | approximately 0 | -0.054399 |

With the sign convention used here, positive is outward and negative is
inward. The vortex-only case produces a weak outward response, consistent
with centrifugal acceleration when no balancing pressure deficit is present.
The pressure-only case produces inward motion. The combined case remains
inward but is slightly weaker than pressure-only because the swirl contributes
an outward centrifugal tendency. This cleanly separates the initial-condition
roles in this idealized short experiment; it does not demonstrate a
self-sustaining tornado or an observed atmospheric process.

### Code and tests

- `atmospheric_fv.py`: moving-wall ghost states, impermeable inviscid wall
  fluxes, shear-aware Rusanov dissipation, and periodic horizontal boundaries
  for canonical benchmarks.
- the pipeline task `validation2` (reproducible benchmark definitions).
- `data/stage5_validation2.json`: combined numerical results.
- `data/acoustic_*.json`, `data/couette_n*.json`, and
  `data/stage5_validation2_radial.json`: case-level records.
- `tests/test_atmospheric_fv.py`: moving-wall, steady Couette residual,
  convergence, and radial-control tests.

Test suite: **43 passed**.

### Remaining limitations

1. The current characteristic boundary has not demonstrated reduced acoustic
   reflection relative to the fixed-reservoir boundary. A more robust
   characteristic/NSCBC treatment or a carefully designed sponge layer is
   still needed.
2. The Couette benchmark validates the wall and shear-flux implementation in
   a canonical laminar setting, not rough-wall turbulence, a Monin–Obukhov
   surface layer, terrain, or atmospheric stability effects.
3. The radial controls are short and coarse. Longer integrations, grid
   sensitivity, angular-momentum budgets, and pressure/centrifugal-force
   diagnostics are needed before stronger dynamical conclusions.
4. The model still lacks terrain, Coriolis effects, moisture, latent heat,
   cloud microphysics, radiation, observed soundings, and empirical tornado
   calibration. It is not a validated tornado reconstruction.


## 6. Унифицированный случай Мура-2013: sounding-инициализация, Кориолис, радарная пара

**Date:** 2026-12-21 · **Status:** implemented and committed. This report
documents the Stage-6 unification of the laboratory into one SI physical
structure, executed strictly with the formulas, constants, operators and data
that already exist in this repository. Every number below is produced by the
committed scripts and stored in the committed protocols under `lab/data/`;
nothing is copied from a previous run.

Source plan: the four unification items (A) split thermal conductivity,
(B) Coriolis, (C) unified vortex diagnostics, (D) observed-sounding coupling —
plus the four-branch HTTP API. Roadmap context: `docs/ROADMAP.md`.

### 1. What was implemented

| Item | Where | What changed |
|---|---|---|
| A. Split conductivity | `lab/atmospheric_fv.py::split_conductivity` | `kappa = (mu_mol/Pr + mu_t/Pr_t) * cp` with `cp = cv + R`, the same closure as `lab/compressible.py`. The pre-Stage-6 behaviour (molecular Pr applied to the total viscosity) is recovered exactly at `mu_t = 0`, so every DNS regression is unchanged. |
| B. Coriolis | `lab/atmospheric_fv.py` RHS | Optional `rotation=True` adds `-f (z_hat x rho*u)` to the two horizontal momentum equations, matching `lab/solver.py`'s `(f*v, -f*u, 0)`. A rotational force does no work, so the total-energy equation receives no Coriolis term (verified bitwise in tests). `f` is either direct SI (`coriolis_f_s1`) or derived from `Ro = U/(f*L)`. |
| C. Unified diagnostics | `lab/atmospheric_fv.py::diagnostics` | The Boussinesq invariant family transferred to SI: full-tensor vortex stretching `omega_i (d_j u_i) omega_j`, molecular dissipation `<2 mu_0 sum S_dev^2>` and SGS dissipation `<2 mu_t sum S_dev^2>`, computed from the same `_gradients()` and `S_dev` machinery the RHS uses — so `solver.py`, `boussinesq.py`, `compressible.py` and `atmospheric_fv.py` are now comparable on one invariant set. |
| D. Observed sounding | `lab/atmospheric_fv.py::load_sounding_profile` | `sounding_csv`/`sounding_utc` config replaces the isothermal background with the observed OUN 72357 profile (12 or 18 UTC, 20 May 2013): `p(z)`, `T(z)` interpolated onto the vertical grid, density from the ideal-gas law. The well-balanced correction is computed from whichever base state is chosen, and conduction acts on the anomaly `T - T_bg` (reference-state formulation), so the resting observed atmosphere remains an exact discrete equilibrium — measured `1.6e-20` in the RHS norm. |
| Four-branch API | `lab/app.py::UnifiedLab` | `/api/reset` accepts `branch` = `ns | boussinesq | compressible | atmospheric_fv`; `/api/step`, `/api/state`, `/api/export.csv`, `/api/export.json` follow the branch. Shared readouts are aliased onto the same physical invariants; the browser UI got a branch selector. |

New research package: `lab/` (`sounding.py`, `radar_reference.py`,
pipeline task `unified_moore`) with this report.

### 2. Cross-branch invariants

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

### 3. Moore coupled case (sounding + Coriolis vs isothermal control)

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

### 4. Radar pair protocol (all pairs `comparable=false`)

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

### 5. Test coverage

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

### 6. What this is, and what it is not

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

### 7. Reproduce

```bash
PYTHONPATH=. python -m pytest tests -q                       # 63 tests
```

```bash
python -m lab.pipeline --only unified_moore \                     # from the repo root
    --set unified_moore.spectral_steps=60 \
    --set unified_moore.atmospheric_steps=60                      # rewrites all protocols
python lab/app.py --branch atmospheric_fv --port 8000             # unified API + UI
```

Protocols: `lab/data/stage6_unified_invariants.json`,
`stage6_unified_moore.json`, `stage6_unified_radar_pairs.json`, plus the two
field exports `stage6_unified_moore_<case>_fields.npz`.


## 7. Сопряжённый случай R2–R4: шторм-относительный фрейм, влага, forward-оператор, чувствительность

**Date:** 2026-12-22 · **Status:** R2 model side, R3 flips (P1/P2/P5) and the
R4 harness implemented and committed. This report documents the work that
turns the verified SI core into a physically anchored Moore-2013 tornado
configuration.

**Scope rule (binding for this stage).** Every relation used is either
(a) already present in the repository at commit `96790cf` — the ideal-gas law
`p = rho R T`, the hydrostatic balance `dp/dz = -rho g`, the Rusanov face
flux, the viscous/Fourier closures of `lab/atmospheric_fv.py`, the buoyancy
variable of `lab/boussinesq.py`, the beam geometry of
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

Every number below is produced by the committed pipeline
(tasks `r2_r3` and `r4_harness` of `lab/pipeline.py`) and stored in
the committed protocols (`lab/data/stage6_r2_seed.json`,
`empirical/data/curated/stage6_r3_comparison.json`); nothing is copied from a
previous run.

Predecessor report: `lab/STAGE6_UNIFIED_REPORT.md` (R1 + the
observational halves of R2/R3). Roadmap context: `docs/ROADMAP.md`.

### 1. What was implemented

| Item | Where | What changed |
|---|---|---|
| R2: storm-relative moving frame | `lab/moving_frame.py` | Tornado duration (2340 s) and survey translation speed (9.525 m s⁻¹ SPC length, 9.261 m s⁻¹ flat-metric geometry) are derived from the committed SPC/NCEI records; the documented time alignment (tornado start 19:56:00Z vs KTLX volume start 20:16:43Z → offset 1243 s, track fraction 0.5312) replaces the previous silent choice. Frame velocity (east 9.108, north 2.789 m s⁻¹, bearing 72.974°) drives the storm-relative environment wind: the observed OUN 72357 profile minus the frame velocity fills `q_ambient`, so the linearized characteristic lateral boundaries feed the observed base-state wind — the ROADMAP R2 "inflow from the R1 base state" mechanism. |
| R2: radar-anchored seed | `lab/moving_frame.py::build_seed_config` | The φ-seed is rotated rigidly into the track frame (exact periodic resampling + vector-component rotation), flipped to the cyclonic sense, and its `velocity_scale_ms` is bounded by the radar couplet's folded peak speed (25 m s⁻¹). The frame origin is the observed couplet midpoint, so the P5 overlap metric measures the model's ability to *hold* the observed anchor rather than a seeded identity. |
| Moisture (native) | `lab/moisture.py` | `MoistAtmosphericFiniteVolume` extends the untouched dry core with three committed-data relations: (a) vapour `r_v(z)` is the committed `mixing_ratio_g_kg` column, transported as the conservative tracer `rho r_v` with the same first-order upwind face fluxes the momentum equation uses; (b) the saturation diagnostic is the data identity `r_vs = r_v / RH` from the committed `rh_percent` column; (c) the moist background uses the committed `theta_k` / `theta_v_k` columns through `T_v = T · theta_v / theta`, and the density follows from the repository's own ideal-gas law `rho = p / (R_d T_v)`. The well-balanced gravity correction is recomputed on `rho`, so the resting observed moist atmosphere is an exact discrete equilibrium (RHS norm < 1e-12, tested). No condensation, no latent heat, no rain. |
| R3: forward operator | `lab/forward_operator.py` | Model SI fields → radar observables: 4/3-earth beam geometry (the same formula as `prepare_moore_sample.beam_height_m`), radial projection `v_r = u sin(az) cos(el) + v cos(az) cos(el) + w sin(el)`, per-ray Nyquist folding `((v+V_n) mod 2V_n) − V_n` with the committed per-ray `V_n`, and the identical central-difference azimuthal-shear stencil applied to both sides on the common (720, 380) polar grid. The track-anchored couplet search reuses `radar_reference._pair_search` verbatim on the forward-operated field. |
| R3: comparability flips | `empirical/data/curated/stage6_r3_comparison.json`, `comparison_manifest.json` | P1/P2/P5 flip to `comparable=true` with a documented forward operator and written rationale; P3/P4 stay false (imposed frame velocity would make the comparison circular; no damage forward model exists). The CI assertion (`empirical/tests/test_stage6_comparability.py`) enforces that every `comparable=true` row references the committed protocol. `compare_model.py` preserves the Stage-6 block when it regenerates the manifest. |
| R4: sensitivity harness | pipeline task `r4_harness` (`lab/pipeline.py`) | Grid ladder (committed default 24→32; the ROADMAP 48→64→96 ladder is one `--set r4_harness.ladder=48,64,96` away), dt refinement with a fixed physical horizon, ±10 % seed ensemble, Coriolis control; a resolution-difference table (raw relative differences of the repository's own diagnostics, no convergence index) with explicit "not a convergence proof" wording; per-run caching under `data/stage6_r4_cache/`. |
| Unified API + UI | `lab/app.py`, `lab/static/` | The atmospheric branch accepts the moisture/frame keys and serves the moist class; `/api/preset/moore` exposes the R2 coupled configuration from the committed records; the browser UI became branch-aware (per-branch controls, SI readout block, slice selector ωz/`|u|`/w/q_v, Moore-2013 preset button). The SI-branch charts now draw real curves (shared-invariant aliases are injected into the whole history, not just the last record). |

### 2. The coupled Moore configuration (committed protocol)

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

### 3. Forward-operator comparison (the earned flips)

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

### 4. R4 harness (code committed, full ladder pending)

The pipeline task `r4_harness` is the deliverable; the heavy runs stay with the
operator. Defaults produce the committed `stage6_r4_sensitivity.json` from
the modest ladder; the ROADMAP ladder is one override away:

```bash
python -m lab.pipeline --only r4_harness                        # committed default
python -m lab.pipeline --only r4_harness \
    --set r4_harness.ladder=48,64,96 --set r4_harness.steps=24  # ROADMAP ladder (hours)
```

The resolution table reports the raw relative difference
`(f_coarse - f_fine) / f_fine` between successive ladder pairs. No
grid-convergence index, formal order or safety factor is assumed; monotonicity
across the full ladder is required before any convergence statement, exactly
as in the Stage-4/5 studies.

### 5. Validation performed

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

### 6. What is deliberately not computed, and why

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

### 7. Reproduction

```bash
cd /home/z/my-project/repo-tornado
python -m lab.pipeline --only r2_r3,full_functions,r4_harness    # R2+R3, 2.1, R4
```

Tests: `cd lab && python -m pytest tests -q` (112 passed at the time of
writing), plus `cd empirical && python -m pytest tests -q` (13 passed).
