<h1 align="center">Tornado Lab</h1>

<p align="center">
  <b>One master equation for the tornado · everything else is a task</b>
</p>

<p align="center">
  A closed dynamical principle (field — axes — cores — phase — envelope),
  stated analytically and verified to machine precision
</p>

![Tornado Lab hero](docs/baku-hero.png)

---

## What this repository is

The repository is built around **one final result — the tornado master
equation**. It lives in [`lab/`](lab/README.md):

- `lab/master_equation.py` — the master equation itself: one evolution
  operator and one metric set that compose **all applied formulas** as a
  single alphabet of 20 letters (φ, Φ, θ_b, …, 𝓣₂, 𝓦, 𝓚, 𝓗), written in
  three equivalent forms, with every letter checked against committed
  protocols;
- `lab/two_cylinder.py` — the corkscrew deepening (2.12): the two-cylinder
  system reduced to **one closed dynamical principle** — the system of five
  objects «field — axes — cores — phase — envelope» — with 17 closed-form
  identities verified to machine precision (no particle simulation, no RK4);
- `lab/data/` — the anchor protocols the letters are verified against
  (immutable experimental records);
- `lab/tests/` — 33 tests covering the master equation and the corkscrew.

Everything else the project accumulated is collected under
[`tasks/`](tasks/README.md) as **independent, frozen tasks**, each in its own
folder with its own README: the legacy numerical ensemble that produced the
anchor protocols, the browser twin of the formulas, the empirical corpus, and
five research packages. Tasks are self-contained; the canonical home of every
formula is `lab/`.

## Repository map

```text
tornado-lab/
├── README.md                     this file
├── LICENSE                       research license (EN/RU)
├── SHA256SUMS.txt                seal over the master-equation artifacts
├── .github/                      CI workflow, issue and pull-request templates
├── docs/                         doc index + repository hero image
├── lab/                          THE CORE: the final master formula
│   ├── master_equation.py        20-letter alphabet, three record forms (CLI: python -m lab.master_equation)
│   ├── two_cylinder.py           corkscrew 2.12: five-object principle, 17 identities (CLI: python -m lab.two_cylinder)
│   ├── data/                     6 anchor protocols + master_equation_assembly.json
│   ├── docs/                     methodology: master_equation.md, two_cylinder.md
│   ├── tests/                    33 tests
│   └── requirements.txt          numpy, scipy
└── tasks/                        everything else, as separate frozen tasks
    ├── lab_stages/               legacy numerical ensemble (22 modules, 26-block pipeline, HTTP app, protocols)
    ├── app/                      cinematic browser console (Vite + React + three.js, formula twins)
    ├── empirical/                Moore 2013 sample + SPC 1950–2025 catalog + NCEI cross-check
    ├── analytical_study/         analytical addendum 2.11
    ├── two_cylinder_tornado/     two-cylinder RK4 animation (historical record)
    ├── tornado_master_equation_lab/  conical master-formula laboratory
    ├── tornado_assembly/         φ-funnel, needles, b-correction, screws, rivets
    ├── phi_point_vortex/         independent φ point-vortex audit
    └── ml-direction/             planned R5 direction: ML on the curated datasets
```

## The master formula in one minute

The master equation states the tornado as **one closed dynamical principle**:

```text
Поле:       ∂u/∂t = P[ u×ω + 𝓑_b(u) + 𝓒(u;f) + 𝓝(u) + 𝓟_π(u;γ) ] − νΔu
Оси:        dA₂/dt = u₁(A₂)          — Helmholtz: the tilted axis winds onto the trunk
Ядра:       dR_ci²/dt = 4ν           — exact Lamb–Oseen core diffusion
Фаза:       ψ(z,t) = k_h·z − Ω_p·t   — helical phase transport
Огибающая:  R_env(z,t) = max(R₁, |A₂| + R_c2) — the cone is preserved
```

with the alphabet of 20 letters φ, Φ, θ_b, T, R, k, β, γ, …, 𝓣₂, 𝓦, 𝓚, 𝓗 —
where the corkscrew letters close the two-cylinder construction:
𝓣₂ (cone envelope), 𝓦 (m=1 wobble/precession), 𝓚 (Kelvin bending waves),
𝓗 (chiral coupling χ = sinβ·cosβ). Key closed identities: k_h = 2/(H·tanα),
χ(z) = 2Hz/(4z²+H²) with ⟨χ⟩ = ln(5)/4, cotβ = 2z/H, Fresnel–Serret
κ = 0.004900919 m⁻¹, τ = 0.004978880 m⁻¹, L_helix = 1788.13 m, n_res = 3.6105,
Burgers–Rott peak ratio 1.1209.

## Quick start

Requirements: Python **3.10+** (numpy, scipy).

```bash
# from the repository root
python -m pip install -r lab/requirements.txt

python -m lab.two_cylinder      # corkscrew identities -> lab/data/two_cylinder_corkscrew.json
python -m lab.master_equation   # assembly + letter checks -> lab/data/master_equation_assembly.json

cd lab && PYTHONPATH=. python -m pytest tests -q    # 33 tests
sha256sum -c SHA256SUMS.txt
```

Both CLIs rewrite their committed protocols byte-identically — the protocols
are immutable experimental records.

## Tasks

| Task | Folder | Status |
|---|---|---|
| Legacy numerical ensemble (solver branches, validation, coupling, extension layer 2.1–2.11, pipeline, HTTP console) | [`tasks/lab_stages/`](tasks/lab_stages/README.md) | frozen; its committed protocols are now the anchors of `lab/` |
| Cinematic browser console (formula twins, `npm run selftest`) | [`tasks/app/`](tasks/app/README.md) | frozen |
| Empirical corpus (SPC/NCEI/NEXRAD, Moore 2013) | [`tasks/empirical/`](tasks/empirical/README.md) | frozen |
| Analytical addendum 2.11 | [`tasks/analytical_study/`](tasks/analytical_study/README.md) | frozen |
| Two-cylinder RK4 animation (historical record) | [`tasks/two_cylinder_tornado/`](tasks/two_cylinder_tornado/README.md) | frozen |
| Conical master-formula laboratory | [`tasks/tornado_master_equation_lab/`](tasks/tornado_master_equation_lab/README.md) | frozen |
| Tornado assembly (φ-funnel, needles, screws, rivets) | [`tasks/tornado_assembly/`](tasks/tornado_assembly/README.md) | frozen |
| Independent φ point-vortex audit | [`tasks/phi_point_vortex/`](tasks/phi_point_vortex/README.md) | frozen |
| ML direction (R5): datasets → feature/target tasks | [`tasks/ml-direction/`](tasks/ml-direction/README.md) | planned |

Per the restructuring decision, the pytest/unittest suites of the frozen
tasks were removed; the only active test suite is the core one in `lab/tests/`
(33 tests). The browser console keeps its embedded `npm run selftest` chain
(part of the console source, a cross-language certificate of the formulas).

## Documentation map

| Document | Contents |
|---|---|
| [`docs/README.md`](docs/README.md) | Index of repository-level documents |
| [`lab/README.md`](lab/README.md) | The core: master equation, corkscrew, protocols, tests |
| [`lab/docs/master_equation.md`](lab/docs/master_equation.md) | Master-equation methodology |
| [`lab/docs/two_cylinder.md`](lab/docs/two_cylinder.md) | Corkscrew 2.12 methodology |
| [`tasks/README.md`](tasks/README.md) | Task index and the frozen-task policy |

## Integrity

- `SHA256SUMS.txt` (repository root) seals the master-equation and corkscrew
  artifacts. Verify with `sha256sum -c SHA256SUMS.txt`.
- `lab/data/` protocols are immutable experimental records: both core CLIs
  reproduce them byte-identically.
- `tasks/tornado_assembly/SHA256SUMS.txt` covers the frozen assembly package.

## License

Copyright © 2026 **Isaev Iskhak Khamzatovich** (ORCID
[0009-0003-7299-0701](https://orcid.org/0009-0003-7299-0701)). All rights
reserved. Released under a research license — see [`LICENSE`](LICENSE).
Viewing, reading, cloning for personal non-commercial academic study, local
runs for reproducibility checks and citation with attribution are permitted;
redistribution of substantial parts, commercial use and misattribution are not.
Third-party public data keep the terms of their original sources.

## Contact

Isaev Iskhak Khamzatovich · [aslan08_05@mail.ru](mailto:aslan08_05@mail.ru) ·
[ORCID 0009-0003-7299-0701](https://orcid.org/0009-0003-7299-0701)
