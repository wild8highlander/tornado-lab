# lab/ — canonical home of the tornado master equation

This folder contains **only the final result**: the master equation of the
tornado and its corkscrew deepening, stated analytically and verified to
machine precision. There are no solvers, no particle simulation and no RK4
integration here — every quantitative claim is a closed-form identity checked
against committed anchor protocols.

> **Status.** The master equation is an exact composition of the formulas
> applied in this repository, verified analytically. It is not a proof of
> Navier–Stokes regularity and not a forecast of a real tornado. The numerical
> ensemble that produced the anchor protocols is frozen in
> [`../tasks/lab_stages/`](../tasks/lab_stages/README.md).

## Contents

| File | What it is |
|---|---|
| [`master_equation.py`](master_equation.py) | The master equation: one evolution operator M(q; k) and one metric set composing all applied formulas as an alphabet of **20 letters** (φ, Φ, θ_b, …, 𝓣₂, 𝓦, 𝓚, 𝓗) in **three equivalent record forms**; every letter checked against the committed protocols. |
| [`two_cylinder.py`](two_cylinder.py) | Corkscrew 2.12: the two-cylinder system reduced to **one closed dynamical principle** — five objects «field — axes — cores — phase — envelope» — with **17 closed-form identities**; closes the master-equation letters 𝓣₂/𝓦/𝓚/𝓗. |
| [`data/`](data/README.md) | Six anchor protocols + `master_equation_assembly.json` (immutable experimental records). |
| [`docs/`](docs/README.md) | Methodology: `master_equation.md`, `two_cylinder.md`. |
| [`tests/`](tests/README.md) | 33 tests (master equation + corkscrew). |
| `requirements.txt` | numpy, scipy (scipy only for the high-precision `quad` of the helix length). |

## Quick start

```bash
# from the repository root
python -m pip install -r lab/requirements.txt

python -m lab.two_cylinder      # 17 corkscrew identities -> lab/data/two_cylinder_corkscrew.json
python -m lab.master_equation   # assembly + letter checks -> lab/data/master_equation_assembly.json

cd lab && PYTHONPATH=. python -m pytest tests -q    # 33 passed
```

Both CLIs rewrite their committed protocols **byte-identically** (same
`indent=1` serializer, no trailing newline) — the protocols are immutable
experimental records.

## The unified dynamical principle

The master equation states the tornado as one closed system of five objects:

```text
Поле:       ∂u/∂t = P[ u×ω + s_mode·𝓑_b(u) + 𝓒(u;f) + 𝓝(u) + 𝓟_π(u;γ) ] − νΔu
Оси:        dA₂/dt = u₁(A₂)          — Helmholtz: vortex lines are material;
                                       differential rotation Ω₁(r) winds the tilted
                                       lateral axis onto the trunk -> conical helix
Ядра:       dR_ci²/dt = 4ν           — exact Navier–Stokes core-diffusion law
                                       (Lamb–Oseen / Burgers–Rott)
Фаза:       ψ(z,t) = k_h·z − Ω_p·t   — helical phase transport
Огибающая:  R_env(z,t) = max(R₁, |A₂(z,t)| + R_c2(z,t)) — the cone is preserved
```

Three equivalent record forms of the master equation are committed:
`MASTER_EQUATION` (assembly over the letter alphabet), `MASTER_EQUATION_LETTERS`
(explicit 20-term alphabet) and `MASTER_EQUATION_CORKSCREW` (the corkscrew
closure, whose check item (g) verifies the 𝓣₂/𝓦/𝓚/𝓗 letters against two_cylinder_corkscrew.json).

## Anchor protocols (`data/`)

| Protocol | Producer (frozen task) | What the master equation checks against it |
|---|---|---|
| `two_cylinder_corkscrew.json` | `lab/two_cylinder.py` | 𝓣₂/𝓦/𝓚/𝓗 letters, 17 identities, `all_ok` |
| `tornado_state.json` | legacy block `tornado_state` (2.6) | design identities of the balanced tornado state |
| `vortex_core.json` | legacy block `vortex_core` (2.8) | core modal speeds |
| `pi_antenna.json` | legacy block `pi_needles` (2.7) | Π-needle stabilizer certificate |
| `radial_fit.json` | legacy block `radial_fit` | generalized radial profile, Δp, R_funnel |
| `experiment.json` | legacy block `gyre_experiment` | numerical trace of the Phase-Gyre Bθ kick |
| `master_equation_assembly.json` | `lab/master_equation.py` | the assembly artifact itself (12 check groups) |

The producers of the five block anchors live in the frozen task
[`../tasks/lab_stages/`](../tasks/lab_stages/README.md). Rerunning those
blocks reproduces `vortex_core.json`, `pi_antenna.json`, `radial_fit.json`
and `experiment.json` byte-identically; `tornado_state.json` additionally
records the wall-times and the scope note of its original commit, so a rerun
reproduces the numeric payload with fresh timing fields. The remaining
committed protocols of the ensemble stay in `tasks/lab_stages/data/`.

## Key closed identities (no free parameters)

- Winding wavenumber from the committed thread optimum: **k_h = 2/(H·tanα)**,
  β(H/2) = 45°.
- Chirality of the cone: **χ(z) = 2Hz/(4z² + H²)**, maximum 1/2 at mid-height,
  mean **⟨χ⟩ = ln(5)/4**.
- Thrust/drift ratio: **cotβ = 2z/H** — linear growth, force parity at z = H/2;
  maximal pumping w_cs = 33.73 m/s.
- Fresnel–Serret of the conical helix: **κ = 0.004900919 m⁻¹**,
  **τ = 0.004978880 m⁻¹**; L_helix = 1788.13 m vs 1218.51 m straight axis.
- Bragg sync with Kelvin modes: **n_res = 2/(π·tanα) = 3.6105** — between
  Kelvin modes 3 and 4.
- Burgers–Rott peak: r_peak/R_c = 1.1209 (e^x = 1 + 2x), V_peak = 83.79 m/s;
  Ω_p = 0.2626056561016273 rad/s; φ-ladder wobble periods 23.93 → 38.71 →
  62.64 s.


See [`docs/master_equation.md`](docs/master_equation.md) and
[`docs/two_cylinder.md`](docs/two_cylinder.md) for the full methodology.
