# Stage 5 — Atmospheric dynamics

## Scope

Stage 5 extends the separate SI finite-volume solver in `atmospheric_fv.py`.
It does not replace the earlier periodic spectral, Boussinesq, or compressible
models. The reference atmosphere and Phi-Gyre-derived initial condition remain
modelling assumptions, not observations.

## 1. Open boundaries: linearized characteristic treatment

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

## 2. Lower-wall interaction

The lower boundary remains impermeable and no-slip. At the wall face, the
first-cell tangential shear is now estimated using the wall-to-cell-centre
distance `dz/2`, giving `tau_tz = 2*mu*u_t/dz`. The lower conductive heat flux
is set to zero (adiabatic wall). This is more explicit than extrapolating the
interior face stress, but it is still a flat, smooth-wall model: no roughness,
terrain, wall functions, or resolved surface-layer similarity profile is
included.

## 3. Dynamically evolving radial flow

No new radial body force or prescribed time-dependent inflow was added.
Radial velocity is computed from the horizontal velocity field relative to
the horizontal domain centre. A negative mean radial velocity indicates
inward motion in this coordinate convention. The diagnostic distinguishes
flow that evolves under the momentum equations from a separately imposed
radial forcing, but the initial Phi-Gyre seed itself already contains a
configured radial-inflow component. Therefore this is not yet evidence that
a tornado-like inflow self-organizes from an initially neutral atmosphere.

## 4. Vortex stretching and convection diagnostics

The solver now reports the mean vertical-vorticity stretching contribution
`omega_x*d(w)/dx + omega_y*d(w)/dy + omega_z*d(w)/dz`, the covariance of
vertical velocity and temperature anomaly, and temperature-anomaly RMS.
These quantities can help track coupling during later integrations. They do
not establish causality or a validated tornado intensification mechanism.

## Reproducibility

From `tornado-lab/` run:

```bash
PYTHONPATH=. pytest -q
PYTHONPATH=. python run_stage5_studies.py
```

Results are written to `data/stage5_studies.json`; the 48³ state is exported
to `data/stage5_atmospheric_48_fields.npz`. The boundary comparison uses
matched 24³ runs, four steps, and `dt=0.01 s`; the larger-grid smoke run uses
48³, two steps, and `dt=0.012 s`.

## Validation limits

A lower reflection coefficient has not yet been demonstrated with a traveling
acoustic pulse and a separated incident/reflected-wave measurement. The wall
stress is unit-tested but has not been validated against a canonical turbulent
boundary-layer benchmark. The current initial condition is not neutral, so
emergent radial inflow cannot yet be isolated from seed-imposed inflow. A
controlled convection/stretching experiment and longer integrations remain
necessary. No empirical tornado reconstruction or forecast is claimed.
