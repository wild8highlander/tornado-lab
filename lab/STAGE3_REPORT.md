# Stage 3 — conservative variable-density compressible branch

## What was implemented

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

## Reproducibility

From `tornado-lab/` run:

```bash
PYTHONPATH=. python -m pytest -q
PYTHONPATH=. python compressible.py --grid 16 --dt 2e-4 --steps 10 \
  --output data/compressible_stage3_run.json \
  --fields data/compressible_stage3_fields.npz
PYTHONPATH=. python run_compressible_studies.py
```

The recorded suite result is **22 passed**. The experiment outputs are stored
in `data/compressible_stage3_studies.json`, `data/compressible_resolution.csv`,
`data/compressible_timestep.csv`, and `data/compressible_stage3_fields.npz`.

## Recorded numerical checks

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

## Explicit limitations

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
