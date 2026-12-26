# lab/ — canonical home of the tornado master equation

This folder contains **one code with one task**: `master_equation.py`, the
master equation of the tornado. It builds the two-cylinder corkscrew
identities, assembles every algebraic formula applied in the repository into
one evolution operator over a 20-letter alphabet, and verifies every letter
against the committed anchor protocols. There are no solvers and no particle
simulation here — every quantitative claim is a closed-form identity checked
against committed anchor protocols.

## Contents

| File | What it is |
|---|---|
| [`master_equation.py`](master_equation.py) | The master equation: one evolution operator M(q; k) and one metric set composing all applied formulas as an alphabet of **20 letters** (φ, Φ, θ_b, …, 𝓣₂, 𝓦, 𝓚, 𝓗) in **three equivalent record forms**; every letter checked against the committed protocols. The same module builds the corkscrew closure — the two-cylinder system reduced to **one closed dynamical principle** (five objects «field — axes — cores — phase — envelope») with **17 closed-form identities**. |
| [`data/`](data/README.md) | Anchor protocols + `master_equation_assembly.json` (immutable experimental records). |
| [`docs/`](docs/README.md) | Methodology: `master_equation.md`. |
| [`tests/`](tests/README.md) | 33 tests. |
| [`tornado_master_equation_lab/`](tornado_master_equation_lab/README.md) | The conical master-formula research package: per-experiment folders with READMEs, panels and committed results. |
| `requirements.txt` | numpy, scipy (scipy only for the high-precision `quad` of the helix length). |

## Quick start

```bash
# from the repository root
python -m pip install -r lab/requirements.txt

python -m lab.master_equation      # corkscrew identities + assembly + letter checks
                                   # -> lab/data/two_cylinder_corkscrew.json
                                   # -> lab/data/master_equation_assembly.json
python -m lab.master_equation --no-write   # verify and print only

cd lab && PYTHONPATH=. python -m pytest tests -q    # 33 passed
```

The CLI rewrites its committed protocols **byte-identically** (same
`indent=1` serializer, no trailing newline) — the protocols are immutable
experimental records.

## The unified dynamical principle

The master equation states the tornado as one closed system of five objects:

```text
Field:      ∂u/∂t = P[ u×ω + s_mode·𝓑_b(u) + 𝓒(u;f) + 𝓝(u) + 𝓟_π(u;γ) ] − νΔu
Axes:       dA₂/dt = u₁(A₂)          — Helmholtz: vortex lines are material;
                                       differential rotation Ω₁(r) winds the tilted
                                       lateral axis onto the trunk -> conical helix
Cores:      dR_ci²/dt = 4ν           — exact Navier–Stokes core-diffusion law
                                       (Lamb–Oseen / Burgers–Rott)
Phase:      ψ(z,t) = k_h·z − Ω_p·t   — helical phase transport
Envelope:   R_env(z,t) = max(R₁, |A₂(z,t)| + R_c2(z,t)) — the cone is preserved
```

Three equivalent record forms of the master equation are committed:
`MASTER_EQUATION` (assembly over the letter alphabet), `MASTER_EQUATION_LETTERS`
(explicit 20-term alphabet) and `MASTER_EQUATION_CORKSCREW` (the corkscrew
closure, whose check verifies the 𝓣₂/𝓦/𝓚/𝓗 letters against two_cylinder_corkscrew.json).

## Anchor protocols (`data/`)

| Protocol | Producer | What the master equation checks against it |
|---|---|---|
| `two_cylinder_corkscrew.json` | `lab/master_equation.py` | 𝓣₂/𝓦/𝓚/𝓗 letters, 17 identities, `all_ok` |
| `tornado_state.json` | `tasks/tornado_state/` | design identities of the balanced tornado state |
| `vortex_core.json` | `tasks/vortex_core_stability/` | core modal speeds |
| `pi_antenna.json` | `tasks/pi_needles/` | Π-needle stabilizer certificate |
| `radial_fit.json` | `tasks/radial_fit/` | generalized radial profile, Δp, R_funnel |
| `experiment.json` | `tasks/solver/` | numerical trace of the Phase-Gyre Bθ kick |
| `master_equation_assembly.json` | `lab/master_equation.py` | the assembly artifact itself |

Rerunning those blocks reproduces `vortex_core.json`, `pi_antenna.json`,
`radial_fit.json` and `experiment.json` byte-identically; `tornado_state.json`
additionally records the wall-times of its run, so a rerun reproduces the
numeric payload with fresh timing fields. The remaining committed protocols
of the ensemble stay in the owning `tasks/<code>/results/` folders.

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
  Ω_p = 0.2626056561016273 rad/s.

See [`docs/master_equation.md`](docs/master_equation.md) for the full methodology.
