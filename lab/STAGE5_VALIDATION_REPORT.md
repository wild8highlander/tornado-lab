# Stage 5 — controlled validation experiments (validation-1)

This report records three targeted checks on the existing finite-volume prototype. These are numerical method checks, not empirical tornado validation.

## 1. Acoustic pulse and boundary comparison

A right-going Gaussian plane acoustic pulse was initialized with the linear acoustic relation `u_x = p'/(rho0*c0)`. Matched runs used a `48 x 8 x 8` grid, `dt=0.025 s`, 800 steps, and the same initial pulse. A probe at `x=1437.5 m` recorded right- and left-going linear acoustic characteristic amplitudes. The reported diagnostic is the peak reflected-to-incident characteristic amplitude ratio, using fixed time windows.

| Boundary treatment | Incident peak (m/s) | Reflected peak (m/s) | Peak ratio |
|---|---:|---:|---:|
| Fixed ambient reservoir | 1.22216 | 0.103875 | 0.08499 |
| Linearized characteristic | 1.35608 | 0.158916 | 0.11719 |

**Result:** in this particular discretization and measurement window, the characteristic treatment did **not** reduce the measured reflected amplitude; its ratio was larger. Therefore Stage 5 cannot claim improved non-reflecting performance. The difference may include numerical dispersion, boundary/ghost-state effects, and imperfect separation by fixed windows. The diagnostic is a single-probe pulse comparison, not a broadband or grid-converged reflection coefficient. This is a negative/ inconclusive result that should guide a boundary-condition revision rather than be hidden.

## 2. Lower-wall stress reconstruction

An analytic linear Couette profile was prescribed, `u(z)=U z/H`, with `U=2 m/s`, `H=1000 m`, and the model's molecular dynamic viscosity `mu=1.81e-5 Pa s`. The analytic wall shear is `tau_w=mu U/H=3.62e-8 Pa`. The wall-face reconstruction returned `3.620000000000001e-8 Pa`, relative error `3.66e-16`.

**Scope:** this checks the wall-face stress formula on an imposed analytic profile. It is not a steady Couette-flow solution of the PDE because the solver's upper boundary is open rather than a moving lid. A true flow benchmark needs a moving-lid boundary or an equivalent body-force/periodic formulation and a mesh-convergence study.

## 3. Zero-initial-radial-velocity experiment

A `24 x 24 x 12` case was initialized with exactly zero radial velocity (maximum roundoff residual `8.9e-16 m/s`) and zero vertical velocity. The horizontal velocity was purely azimuthal, with peak `4.85 m/s`. A Gaussian low-pressure core was also prescribed, with peak deficit `588.54 Pa`. After 12 steps at `dt=0.02 s` (`t=0.24 s`), mean radial velocity in the annulus `250 < r < 2200 m` was `-0.05430 m/s`.

**Interpretation:** radial motion develops from a zero-radial-velocity initial state. However, the initial pressure deficit already supplies an inward pressure-gradient force. This does **not** demonstrate spontaneous inflow from a horizontally neutral atmosphere, nor vortex-only self-organization. A next discriminating experiment should separately compare (a) swirl only with pressure in radial balance, (b) pressure deficit only, and (c) both together, with matched initial thermodynamic states.

## Reproduction

From `tornado-lab/`:

```bash
PYTHONPATH=. python run_stage5_validation.py
PYTHONPATH=. pytest -q
```

The machine-readable output is `data/stage5_validation.json`.

## Conclusions and unresolved work

- The current characteristic boundary implementation fails to show lower reflection in this controlled test. Revise its numerical boundary flux/characteristic reconstruction and repeat the pulse test at multiple resolutions and amplitudes.
- The wall shear reconstruction matches the imposed linear profile, but a full wall-bounded flow benchmark remains outstanding.
- Radial flow appears from zero initial radial velocity, but the seeded pressure deficit is a direct cause. The mechanism must be isolated with factorial initial-condition controls.
- All reference-state and vortex parameters remain idealized assumptions, not observationally calibrated values.
