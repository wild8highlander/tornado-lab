<h1 align="center">Tornado Lab</h1>

<p align="center">
  <b>One master equation for the tornado · one code, one task</b>
</p>

<p align="center">
  A closed dynamical principle (field — axes — cores — phase — envelope),
  stated analytically and verified to machine precision
</p>

![Tornado Lab hero](docs/baku-hero.png)

---

## What this repository is

The repository is built around **one final result — the tornado master
equation**. It lives in [`lab/`](lab/README.md) as **one code with one
task**, `lab/master_equation.py`:

- one evolution operator and one metric set that compose **all applied
  formulas** as a single alphabet of 20 letters (φ, Φ, θ_b, …, 𝓣₂, 𝓦, 𝓚, 𝓗),
  written in three equivalent forms;
- the two-cylinder corkscrew closure: the two-cylinder system reduced to
  **one closed dynamical principle** — five objects «field — axes — cores —
  phase — envelope» — with 17 closed-form identities verified to machine
  precision (no particle simulation, no RK4);
- every letter checked against the committed anchor protocols in
  [`lab/data/`](lab/data/README.md);
- [`lab/tests/`](lab/tests/README.md) — 33 tests re-deriving every identity.

The conical research package that develops the master formula through a full
3D pipeline is [`lab/tornado_master_equation_lab/`](lab/tornado_master_equation_lab/README.md)
— one folder per experiment, each with a README, committed results and an
offline panel.

## Repository map

```text
tornado-lab/
├── LICENSE                       research license (EN/RU)
├── SHA256SUMS.txt                seal over the master-equation artifacts
├── .github/                      CI workflow, issue and pull-request templates
├── docs/                         repository hero image
├── lab/                          THE CORE: the final master formula
│   ├── master_equation.py        one code, one task: 20-letter alphabet,
│   │                             corkscrew closure, letter checks
│   │                             (CLI: python -m lab.master_equation)
│   ├── data/                     anchor protocols (immutable experimental records)
│   ├── docs/                     methodology: master_equation.md
│   ├── tests/                    33 tests
│   ├── tornado_master_equation_lab/  conical master-formula research package
│   │                             (one folder per experiment: README + results + panel)
│   └── requirements.txt          numpy, scipy
├── app/                          browser engine console: live solver on a zoomable grid (Vite + React + three.js + WebGL2)
├── empirical/                    Moore 2013 sample + SPC 1950–2025 catalog + NCEI cross-check
├── ml-direction/                 machine-learning usage guide for the curated datasets
└── tasks/                        the ensemble — one folder per code
    ├── index.html                visual catalog of the code folders (offline panels)
    ├── pipeline/                 the 26-block ensemble orchestrator
    ├── console/                  zero-framework HTTP console with its static UI
    ├── solver/ · boussinesq/ · compressible/ · atmospheric_fv/
    ├── sounding/ · moisture/ · moving_frame/ · radar_reference/
    ├── forward_operator/ · radial_fit/
    ├── operators/ · full_functions/ · lattice/ · lattice_eigen/
    ├── needle_model/ · needles/ · needle_derivation/ · needle_coupling/
    ├── vortex_grid_lab/ · tornado_state/ · pi_needles/ · vortex_core_stability/
    └── data/                     shared model fields (npz) exchanged by the blocks
```

## The master formula in one minute

The master equation states the tornado as **one closed dynamical principle**:

```text
Field:      ∂u/∂t = P[ u×ω + 𝓑_b(u) + 𝓒(u;f) + 𝓝(u) + 𝓟_π(u;γ) ] − νΔu
Axes:       dA₂/dt = u₁(A₂)          — Helmholtz: the tilted axis winds onto the trunk
Cores:      dR_ci²/dt = 4ν           — exact Lamb–Oseen core diffusion
Phase:      ψ(z,t) = k_h·z − Ω_p·t   — helical phase transport
Envelope:   R_env(z,t) = max(R₁, |A₂| + R_c2) — the cone is preserved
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

python -m lab.master_equation   # corkscrew identities + assembly + letter checks
                                # -> lab/data/two_cylinder_corkscrew.json
                                # -> lab/data/master_equation_assembly.json

cd lab && PYTHONPATH=. python -m pytest tests -q    # 33 tests
sha256sum -c SHA256SUMS.txt
```

The core CLI rewrites its committed protocols byte-identically — the
protocols are immutable experimental records.

## The ensemble

| Part | Folder | What it holds |
|---|---|---|
| The ensemble — one folder per code (README + run artifacts + offline panel) | [`tasks/`](tasks/index.html) | 24 code folders; its committed protocols are the anchors of `lab/` |
| Browser engine console (live solver, zoomable grid, cinematic frame, formula twins, `npm run selftest`) | [`app/`](app/README.md) | the cross-language certificate of the formulas, computed in the browser |
| Empirical corpus (SPC/NCEI/NEXRAD, Moore 2013) | [`empirical/`](empirical/README.md) | the observational layer |
| Conical master-formula research package | [`lab/tornado_master_equation_lab/`](lab/tornado_master_equation_lab/README.md) | 21 experiment folders with READMEs, panels and committed results |

The browser console keeps its embedded `npm run selftest` chain (part of the
console source, a cross-language certificate of the formulas): 34 checks -- the FFT
against a naive DFT, the 18 corkscrew identities to machine precision, the
3-D solver normalisation and divergence-free projection, and the cyclostrophic
balance of the design state.

### Running the console

```bash
cd app
npm ci
npm run dev        # http://localhost:5173 -- the live console
npm run build      # production bundle in app/dist
npm run selftest   # 34 physics checks
```

A ready-to-run bundle ships with the archive: `app/start-console.py`
(`start-console.sh` / `start-console.bat`) serves `app/dist` and opens the
browser. The console is a modern ES-module app with a module worker, so it
must be served over HTTP -- browsers block both on `file://` pages.

### The cinematic frame

The field is not a coloured image but a live spectral solve drawn analytically
in the fragment shader: Catmull-Rom interpolation of the grid, iso-contours, an
adaptive metric grid, and a camera with inertia. The frame is then graded like
a film -- linear-light HDR target, bright pass, bloom, an anamorphic streak,
ACES tonemap, colour grade, chromatic aberration, grain, vignette and a
letterbox sized to the shape of the screen.

### The chase

The console adds a playable run around the funnel the solver draws. The
vehicle is pushed by the model's own ground-level profile: the tangential
wind and the pressure deficit follow the Rankine shape function with the
r_c and u_θ the engine reports at the surface, so the core is where the
physics puts it and the deficit is what breaks the vehicle. A radiosonde
(Space) is launched into the inflow, is dragged by the vortex and records
r_c, u_θ and Δp while it is inside the core -- the closer to the axis it
launches, the smaller the reading error, and the closer it flies the worse
the vehicle fares.

Nothing in the chase changes the engine: the physics modules, the
certificate and the selftests stay exactly as they were.

### The storm layer

The console carries an outer visual skin over every mode: a cumulonimbus
ceiling above the working surface, rain over the whole frame, a lightning
bolt that reaches the prairie, a lit horizon and a screen-wide flash. It is
decoration in the same sense as the debris and the dust — nothing in it is
read from the solver.

The ceiling is a fractal noise field shaped into an anvil, a trunk and a
shelf base, lit from the upper left so the billows read as volume; it is
painted once per resize and then drifts. The intensity follows the mode: the
data modes (Field, Corkscrew, Certificate) carry the full storm, while the
3-D cinema keeps its own sky and its own lightning and only gets the rain.

Switch it off and on with the `ATM` button in the top bar or from the
command palette (`Ctrl K` → *Atmosphere: the storm layer*). A photo plate may
replace the procedural ceiling: drop a wide storm sky into
`app/public/storm/plate.jpg` — see
[`app/public/storm/README.md`](app/public/storm/README.md).

## Documentation map

| Document | Contents |
|---|---|
| [`lab/README.md`](lab/README.md) | The core: master equation, corkscrew, protocols, tests |
| [`lab/docs/master_equation.md`](lab/docs/master_equation.md) | Master-equation methodology |
| [`lab/tornado_master_equation_lab/README.md`](lab/tornado_master_equation_lab/README.md) | The research package: 21 experiments |
| [`tasks/index.html`](tasks/index.html) | Visual catalog of the code folders (offline panels) |
| [`tasks/README.md`](tasks/README.md) | Folder-per-code policy and the ensemble run commands |

## Integrity

- `SHA256SUMS.txt` (repository root) seals the master-equation and corkscrew
  artifacts. Verify with `sha256sum -c SHA256SUMS.txt`.
- `lab/data/` protocols are immutable experimental records: the core CLI
  reproduces them byte-identically.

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

---

## What is not in this archive

The archive holds the application itself: the source, the production bundle,
the master-equation core in Python and the documentation images. The bulky
research corpora -- the observational layer (empirical/), the ensemble of task
folders (tasks/), the conical lab package (lab/tornado_master_equation_lab/)
and the SHA256SUMS.txt seal over them -- stay in the full repository:

<https://github.com/wild8highlander/tornado-lab>
