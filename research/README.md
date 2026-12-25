# research/ — autonomous research packages

Five independent research packages that sit on top of the numerical
laboratory. Each package owns its scripts, data, results, tests and README; none
of them modifies the committed protocols in `lab/data/`.

| Package | Purpose | Entry points | Committed outputs | Tests |
|---|---|---|---|---:|
| [`phi_point_vortex/`](phi_point_vortex/README.md) | Independent φ point-vortex audit: symmetric quadruplet, zero-drift identity, cubic/direct spectrum, trajectory and dt convergence | `run_audit.py`, `phi_model.py` | `results/` (headline, audit, trajectories, convergence) | 8 |
| [`analytical_study/`](analytical_study/README.md) | Analytical addendum (2.11) to sections 2.7/2.8: scale invariance, Kelvin-band Q₁, golden step, screw trace, rivet thresholds, Burgers–Rott, non-normal transient | `scripts/full_analysis.py`, `generate_plots.py`, `deep_analysis.py`, `screw_thread_analysis.py`, `b_correction_analysis.py` | `data/*.json`, `plots/01`–`07` | — (browser selftest in `app/`) |
| [`tornado_assembly/`](tornado_assembly/README.md) | Structural tornado assembly: φ-funnel, needle bends, b-correction and water, screws/debris, rivets, rating scaling, honest empirical comparison | `scripts/phi_funnel.py` … `scripts/make_plots.py` (fixed order) | `data/`, `plots/01`–`07`, `REPORT.md` | 12 |
| [`tornado_master_equation_lab/`](tornado_master_equation_lab/README.md) | Conical master-formula laboratory v1–v7: lateral and piercing cylinders, mirror hyperbolas, 3D lattice operator, debris lift, Newton audit, EM diagnostics, stretched grid, radar profiles | `scripts/run_research.py`, `run_3d_lab.py`, `run_debris_lift_lab.py`, `run_newton_audit.py`, `run_v5_full_benchmark.py`, `run_v6_corner_flow_experiment.py`, `run_v7_radar_abscissa.py`, `render_cinematic_scene.py` | `results/01`–`12`, `results/*_protocol.json` | 25 |
| [`two_cylinder_tornado/`](two_cylinder_tornado/README.md) | Two-cylinder conical tornado animation and metrics: main + inclined Lam–Oseen column, wobble/jitter, φ scaling ladder | `two_cylinder_tornado.py [--quick]` | `frames/`, `results/` (GIF, MP4, summary, JSON) | — |

## Conventions shared by the packages

- `scripts/` — runnable Python scripts (standalone or with a small import path
  insert for sibling helpers).
- `tests/` — pytest / unittest checks against the committed outputs.
- `data/` or `results/` — committed numerical records and figures.
- `README.md` — English description of the package: purpose, layout, commands,
  outputs and honest limits.

## Run everything quick

```bash
# φ point-vortex audit (8 tests)
cd research/phi_point_vortex && python -m unittest discover -s tests -v

# tornado assembly (12 tests + whole-package checksum)
cd research/tornado_assembly && python -m pytest tests -q && sha256sum -c SHA256SUMS.txt

# master-equation lab (25 tests)
cd research/tornado_master_equation_lab && PYTHONPATH=. python -m pytest tests -q
```

Requirements per package: `numpy`, `scipy`, `matplotlib` for the scientific
packages; `numpy`, `matplotlib`, `Pillow` (and optionally `ffmpeg` for MP4) for
`two_cylinder_tornado`. The root [`README.md`](../README.md) has the complete
map and the main numerical results.

Some long-form research reports inside the packages (`REPORT.md`,
`REPORT_DEEP_ADDENDUM.md`, `*_THEORY.md`, `RESEARCH_ROADMAP.md`) are kept in
Russian as archival records of the original research; each package README
summarizes them in English.
