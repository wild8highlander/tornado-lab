# Methodology of the tornado master equation

`lab/master_equation.py` is one code with one task: it builds the
two-cylinder corkscrew identities, assembles every algebraic formula applied
in the repository into one evolution operator over a 20-letter alphabet, and
verifies each letter against the committed anchor protocols in `lab/data/`.
Running it rewrites both anchor artifacts byte-identically.

```bash
python -m lab.master_equation             # from the repository root
python -m lab.master_equation --no-write  # verify and print only
cd lab && PYTHONPATH=. python -m pytest tests -q
```

## The letter alphabet

The operator M(q; k) composes the formulas of the repository as 20 letters:

| Letter | Family | Where the formula lives |
|---|---|---|
| `N_rot`, `B_b`, `C(f)`, `phi-seed`, `L_visc` | spectral_ns_phase_gyre | `tasks/solver/solver.py` |
| `G(Cs)` | boussinesq_les | `tasks/boussinesq/boussinesq.py`, `tasks/atmospheric_fv/atmospheric_fv.py` |
| `F_FV`, `M`, `C(f) SI` | atmospheric_fv_si | `tasks/atmospheric_fv/atmospheric_fv.py`, `tasks/moisture/moisture.py` |
| `U_hold`, `q*` | tornado_state | `tasks/tornado_state/tornado_state.py` |
| `N_needles` | needle_models + needle_coupling | `tasks/needle_model`, `tasks/needles`, `tasks/needle_derivation`, `tasks/needle_coupling` |
| `P_pi` | pi_needles | `tasks/pi_needles/pi_needles.py` |
| `R_radial` | radial_fit | `tasks/radial_fit/radial_fit.py` |
| `S_core` | vortex_core | `tasks/vortex_core_stability/vortex_core_stability.py` |
| `A_lattice` | lattice_jacobian + lattice_eigen | `tasks/lattice/lattice.py`, `tasks/lattice_eigen/lattice_eigen.py` |
| `T2`, `W`, `K`, `H` | two_cylinder_corkscrew | `lab/master_equation.py` (this module) |

The control vector `k` carries every parameter of the formulas: one field per
control-panel element of `tasks/console/static/index.html` and one per
`DEFAULT_CONFIG` key; nothing outside `k` enters the operator.

## Record forms

Three equivalent forms are committed in
`master_equation_assembly.json`:

1. `dimensionless_ns` — the rotational spectral form of the branch solver;
2. `si_finite_volume` — the conservative SI form of the atmospheric branch;
3. `corkscrew_unified_principle` — the five-object system (field, axes,
   cores, phase, envelope) that closes the letters `T2/W/K/H`.

## The corkscrew closure

The two-cylinder system is reduced to one closed dynamical principle. The
lateral cylinder axis is a conical helix wound onto the trunk. Closed forms
(machine-precision checked):

- winding wavenumber `k_h = 2/(H tan(alpha))` — the chiral optimum puts the
  thread pitch angle `beta` at exactly 45 deg at mid-height;
- chirality `chi(z) = 2Hz/(4z^2 + H^2)`, maximum 1/2 at `z = H/2`, mean
  `ln(5)/4` (exact antiderivative);
- thrust/drift ratio `cot(beta) = 2z/H`, force parity at `z = H/2`;
- Fresnel–Serret curvature/torsion of the conical helix — closed forms
  verified against finite-difference geometry of the curve itself;
- helix length — closed `asinh` form verified against quadrature;
- Bragg synchronism `n_res = 2/(pi tan(alpha))` between Kelvin modes 3 and 4;
- Burgers–Rott peak `r_peak/R_c = sqrt(x*)` with `e^x = 1 + 2x`;
- core diffusion `R_c^2(t) = R_c0^2 + 4 nu t` (exact Navier–Stokes law).

## Verification

The assembly verifies: phi geometry and `theta_b` (closed), the tornado
design identities against `tornado_state.json`, the modal core rates against
`vortex_core.json`, the rebuilt pi-antenna `gamma` against `pi_antenna.json`,
the generalized profile against `radial_fit.json`, the Btheta numerical
trace against `experiment.json`, and the 17 corkscrew identities against
`two_cylinder_corkscrew.json`. The 33 tests of `lab/tests/` re-derive every
identity independently.
