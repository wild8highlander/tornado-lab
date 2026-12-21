# Stage 4 — atmospheric geometry and SI finite-volume prototype

## Scope and provenance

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

## Physical domain and units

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

## Numerical formulation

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

## Reproducible checks

Run from `tornado-lab/`:

```bash
PYTHONPATH=. pytest -q
PYTHONPATH=. python run_stage4_studies.py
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

## Remaining limitations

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
