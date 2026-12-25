# analytical_study/ — analytical addendum (section 2.11)

A reproducible research package that adds exact analytical consequences of the
certified modules of Tornado Lab: `lab/pi_needles.py` (2.7),
`lab/vortex_core_stability.py` (2.8) and their browser twins in
`app/src/physics/` and `app/src/scene/certifiedOverlay.ts`. It also contains
separate analyses of **screws**, **rivets** and **trunk flare**.

## Layout

```text
analytical_study/
├── README.md                     this file
├── REPORT.md                     full scientific report, sections 1–6 (RU, archival)
├── REPORT_DEEP_ADDENDUM.md       Burgers–Rott bridge, breakdown ODEs, non-normal (m=0, m=2) coupling (RU, archival)
├── SCREW_THREAD_THEORY.md        Frenet–Serre geometry, steel-length law, 3D drag projector, Bragg synchronism, optimum β* (RU, archival)
├── B_CORRECTION_THEORY.md        b = 1/(4π + 2√3): three fixing nodes (RU, archival)
├── scripts/
│   ├── full_analysis.py          main protocol: CERTIFIED_GAMMA check, C_{n_θ} multipoles, screw layout, 2.8 thresholds, breakdown ODEs
│   ├── generate_plots.py         figures 01–05 (run after full_analysis.py)
│   ├── deep_analysis.py          DEEP addendum: Burgers–Rott bridge, dynamic flares, non-normal mode matrix
│   ├── screw_thread_analysis.py  thread geometry, length conservation, optimum J(β), figure 06
│   └── b_correction_analysis.py  b-correction sensitivity, figure 07
├── data/
│   ├── analytical_study_results.json   main report results (immutable protocol)
│   ├── deep_analysis_results.json      DEEP addendum protocol
│   ├── screw_thread_advanced.json      screw-thread protocol
│   └── b_correction_results.json       b-correction protocol
└── plots/
    ├── 01_scale_invariance_and_kelvin.png
    ├── 02_symmetry_harmonics_golden_step.png
    ├── 03_screw_helix_tradeoff.png
    ├── 04_rivets_modal_thresholds.png
    ├── 05_vortex_breakdown_flare.png
    ├── 06_screw_thread_advanced.png
    └── 07_b_correction_sensitivity.png
```

The four `.md` reports are kept in Russian as archival research records; this
README summarizes the package and its commands in English.

## Reproduce

Requirements: Python 3.10+, `numpy`, `scipy`, `matplotlib`.

```bash
cd research/analytical_study
python3 scripts/full_analysis.py
python3 scripts/generate_plots.py
python3 scripts/deep_analysis.py
python3 scripts/screw_thread_analysis.py
python3 scripts/b_correction_analysis.py
```

Each script rewrites its files in `data/` and `plots/`. Reference control
(2026-12-23): all four JSON protocols reproduce with 0 differences at a 1e-12
tolerance; figures reproduce to PNG timestamp accuracy.

## Key results

- **Certificate reproduced:** γ = 1.3728838912813e-3 s⁻¹ (`CERTIFIED_GAMMA`
  difference 0.000e+00); γ/S_θ is invariant to the core radius R_c.
- **Kelvin band:** Q₁ ≈ 936.9; the band is invariant under trunk flare
  (Γ = const).
- **Symmetry:** the m = 1 and m = 2 angular moments vanish identically (exact
  radar invisibility); the golden collar step 458/1200 suppresses the
  m = 4 harmonic 50.9× (to 0.0197), m = 8 5.26×, m = 12 30.5×.
- **Screw trace:** η_lat + η_heave = 2 exactly; steel-length identity
  L_screw = L_needles = π·n_θ·R_c to 1.7e-16.
- **Rivets and flare:** quadrupole rivet threshold d₂ ≥ 0.130 (2.17× the
  hypothetical 0.06); static flare threshold κ_crit ≈ 1.792.
- **Burgers–Rott:** exact Navier–Stokes solution with the honest correction —
  the true velocity peak lies at 1.1209·R₀ with V_peak = 1.0096·V₀.
- **Non-normal transient:** quadrupole burst a₂^max ≈ 0.326 at t ≈ 30.5 s even
  in a fully stable pair.
- **b-correction:** b = 1/(4π + 2√3) = 0.062381194121; additive and
  multiplicative fixing nodes and their sensitivity (figure 07).

## Integration with the repository

- The browser selftest for these invariants is
  [`app/src/physics/analytical_invariants.selftest.ts`](../../app/src/physics/analytical_invariants.selftest.ts)
  and is part of `npm run selftest`.
- The numerical protocols `data/*.json` are committed as immutable records.
- Methodology index for sections 2.7/2.8: [`lab/docs/overview.md`](../../lab/docs/overview.md).

## Provenance

The package was received as the archive `tornado_lab_analytical_study_v4.zip`
(SHA-256 `0c561da38746cf53848b6fa8ce25d5a9f745ac3b5dd05a114ee9fdd238b0f2b6`)
and integrated. Only this README, the script paths (`scripts/`) and the folder
names were adjusted for the repository layout; the numerical content is
unchanged.
