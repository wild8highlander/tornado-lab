# The tornado construction set (balanced states on the lattice)


**Status: verified construct, 2026-12-23.** The laboratory so far *diagnoses* and
*linearises* the tornado-capable dynamics (2.1-2.5). This brick *constructs*:
a full tornado state — rotation, gradient-wind pressure deficit, background
tracer — built directly on the repository's own finite-volume lattice,
balanced against the repository's own RHS, held exactly by the repository's
own well-balancing trick, and analysed linearly through the repaired 2.2
lattice matrix. The deliverable is the mathematical form the owner asked
for: **a tornado the lattice can hold, perturb and analyse.**

## 1. What is derived vs designed

**Repository relations (no imports).**

- The cyclostrophic identity `dp/dr = rho * u_theta^2 / r` is the radial
  component of the repository's own momentum balance specialised to pure
  rotation; its closed-form integral for the design profile is algebra.
- The discrete pressure response operator `d(rhs_m)/d(p)` is derived from
  the repository's own flux structure: the momentum rows of the shear-aware
  Rusanov flux carry the face pressure `0.5 (p_L + p_R)` in their central
  part and no pressure in their jump part, so the response is the
  wrap-periodic centred difference on the lateral axes and the wall-face
  one-sided rows on z (the bottom cell responds `+0.5 (p_0 - p_1)/dz`).
- The holding force `C = -rhs(q)` is the repository's own well-balancing
  trick (`_hydrostatic_correction`) generalised from the resting state to
  the tornado state.
- The surface heat flux (2.6b) is a boundary value of the repository's
  existing Fourier closure — a scenario choice, not a new formula.

**Design choices (documented, not hidden).** The tangential profile
`u_max * (r/rc) * exp(-(r^2 - rc^2)/(2 rc^2))` is a design parameter of the
construct — exactly like the needle constants and the seed taper
family. Its consequences are derived identities: near the axis
`u_theta ~ sqrt(e) u_max r / rc`, so the exact core vorticity is
`2 sqrt(e) u_max / rc` (solid-body limit), the Stokes circulation
`Gamma(R) = 2 pi R u_theta(R)`, and the closed-form pressure deficit
`-0.5 e rho u_max^2 exp(-r^2/rc^2)` (the square of the tangential wind
carries `e^{+1}` after the shift — verified by test to finite-difference
precision).

## 2. The construction pipeline

1. **Design state**: laterally uniform background density (the observed
   sounding's virtual-temperature profile), the barotropic azimuthal wind,
   the closed-form deficit referenced to the far field.
2. **Discrete balance** (optional polish): iterate the exact pressure
   response operator in gauge'd least squares, `G^T G dp = -G^T R_h` — the
   discrete gradient-wind balance. Corrections are constrained
   depth-uniform, which preserves the exact vertical balance: the z
   momentum rows of the constructed state stay at the well-balanced
   background level (`1e-11`, tested).
3. **Exact hold**: `C = -rhs(q)` makes the state an exact fixed point of
   `rhs + C` — the lattice holds the tornado (zero drift over held steps,
   tested bit-for-bit).
4. **Linear analysis**: the 2.2 lattice matrix at the tornado state gives
   the growth rates of the normal modes (`exp(tA)`), independent of any
   norm choice.

## 3. What the committed protocol records (8^3, u_max = 30 m/s, rc = 1875 m)

| Quantity | Value |
|---|---|
| Tangential wind max | 29.99 m/s (design 30) |
| Core vorticity (discrete max / exact identity `2√e·u_max/rc`) | 0.045 / 0.053 s^-1 |
| Legacy PDF formula `2·u_max/rc` (comparison only) | 0.032 s^-1 (= exact/√e) |
| Pressure deficit centre (state / identity) | -1229 / -1358 Pa |
| Circulation at 1 km (Stokes) | 1.44e5 m^2 s^-1 |
| Momentum residual (before -> after polish) | 0.60 -> 0.65 N m^-3 scale |
| Physical centripetal forcing scale | 0.53 N m^-3 |
| z-momentum rows (well-balanced background) | 1.1e-11 N m^-3 |
| Held fixed point: residual / drift | 0.0 / 0.0 over 3 Heun steps |
| Spectral abscissa (2.2 matrix at the state) | +2.0e-3 s^-1 |

## 4. The honest finding: numerical viscosity of the shear-aware flux

The two pieces of the face flux (`0.5 (f_L + f_R)` and `-0.5 a jump`) are
individually **first-order** at a resolved vortex and largely cancel in the
sum: at the committed configuration the central piece carries ~5.0 N m^-3
rms and the dissipative piece ~-5.0, while the full residual is 0.65. The
scheme's numerical viscosity `nu ~ 0.5 a dx` (~1.3e2 m^2 s^-1 at 8^3)
dominates the discrete momentum budget of the vortex core. Consequences,

- a discrete gradient-wind balance **cannot** be closed by a pressure field
  alone — the pressure-cancelable share of the residual is the small
  difference of two large pieces;
- the exact holding force is the mechanism that closes it: it absorbs the
  whole residual (including the dissipation) and vanishes under grid
  refinement;
- the residual halves when the grid doubles (first-order consistency,
  measured 8^3 -> 16^3).

## 5. Stratification: control and warm core (T1)

`build_tornado_state` remains the depth-uniform control. Before the pressure
correction its relative radial error is `|rho_bg[0]/rho_bg[z] - 1|`: about
15% averaged over the eight Moore levels, **29.16% at the top cell**.

`build_warm_core_state` prescribes `f = exp(-(z-z[0])/H)` with `H=5000 m`
by default. This is a design choice, not a fit to observed vortex winds.
The wind is `sqrt(f) u_theta(r)`, so the cyclostrophic deficit at background
density is `p' = -0.5 e rho_bg(z) f u_max² exp(-r²/rc²)`. A weakening wind
allows a warm anomaly; decreasing background density alone does not guarantee one.

Use `rho' = -D_z p'/g`, where `_wall_rows_1d` returns **minus** the centred
vertical derivative with half one-sided differences at the two walls. This
cancels the perturbation in vertical momentum without a holding force.
The solver sets `E = (p_bg+p')/(gamma-1) + rho |u|²/2`. The reported core
anomaly uses `T=p/(rho R)` at the nearest cell relative to the same closure
on the background; moisture tracers are unchanged. Wall rows affect the
anomaly at both ends. The radial force still has a small discrepancy because
centripetal force uses the perturbed density, not just `rho_bg`.

`lab/data/warm_core.json` compares both Gaussian designs **before** any
least-squares adjustment, at equal base wind and radius. On each level it
reports `||dp/dr - rho u_theta²/r||₂ / ||rho u_theta²/r||₂` over interior
cells with `0 < r <= 2 rc`. The analytic derivative is `-2 r p'/rc²`;
a second estimate projects centred Cartesian pressure differences onto the
radial direction. Neither measures the full dissipative FV residual. This is
an initial balance test, not a steady solution of every evolution equation.

## 6. Surface heat flux (2.6b)

`SurfaceHeatedAtmosphere` replaces the adiabatic bottom-wall value of the
Fourier closure with a prescribed flux `F` [W m^-2]. Verified: the rest
state heats at exactly `dE/dt = F/dz` and `dT/dt = F/(rho cv dz)` (1e-12);
`F = 0` is bit-for-bit the parent solver; the 2.2 conduction Jacobian is
unaffected (`F` is prescribed, not a state function). This is the convective
driving knob for genesis scenarios — a companion to the observed-sounding
CAPE the repository already reports.

## 7. Scope rule

No formula is imported: every operator is a derivative or algebraic identity
of relations already in `lab/atmospheric_fv.py` (five dry conservative
components; no moisture), the optional moist extension `lab/moisture.py`
(`q_m = (q, ρ r_v)`), `lab/lattice.py` and `lab/operators.py`. The tangential profile is a declared design
parameter; nothing about real tornadoes is claimed beyond the identities.

## 8. Reproduction

```bash
# From the repository root
python -m pytest lab/tests/test_tornado_state.py -q
python -m lab.pipeline --only warm_core                     # T1
python -m lab.pipeline --only tornado_state                   # из корня: 2.6 protocol
python -m lab.pipeline --only tornado_state --set tornado_state.grid=16 \
    --set tornado_state.rc=1000 --set tornado_state.no_spectrum=true
```
