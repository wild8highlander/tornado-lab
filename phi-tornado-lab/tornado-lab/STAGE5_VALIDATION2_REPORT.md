# Stage 5 — Validation 2 report

## Summary

This validation round replaces three weak checks from Validation 1 with
controlled numerical benchmarks. It modifies the finite-volume solver and
keeps the earlier spectral, Boussinesq, LES, and compressible branches intact.
No observational tornado data or empirical calibration are used.

## 1. Acoustic open-boundary test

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

## 2. Moving-wall Couette benchmark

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

## 3. Radial-flow controls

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

## Code and tests

- `atmospheric_fv.py`: moving-wall ghost states, impermeable inviscid wall
  fluxes, shear-aware Rusanov dissipation, and periodic horizontal boundaries
  for canonical benchmarks.
- `run_stage5_validation2.py`: reproducible benchmark definitions.
- `data/stage5_validation2.json`: combined numerical results.
- `data/acoustic_*.json`, `data/couette_n*.json`, and
  `data/stage5_validation2_radial.json`: case-level records.
- `tests/test_atmospheric_fv.py`: moving-wall, steady Couette residual,
  convergence, and radial-control tests.

Test suite: **43 passed**.

## Remaining limitations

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
