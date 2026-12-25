# phi_point_vortex/ — independent φ point-vortex audit

Independent, reproducible audit of the φ point-vortex construction used as the
seed idea of Tornado Lab: the symmetric quadruplet with ratio
**R₁/R₂ = φ = (1 + √5)/2**, its zero-drift identity, spectrum, trajectory
frequency and dt convergence. The audit is deliberately separate from the
numerical laboratory and does not import or execute any upstream program.

**Validation status:** point-vortex reproducibility only; no tornado or DNS
validation.

## Layout

```text
phi_point_vortex/
├── README.md            this file
├── phi_model.py         model: φ identities, quadruplets, spectrum, trajectory, energy proxy
├── run_audit.py         reproducible audit driver
├── tests/
│   └── test_phi_model.py    8 unittest checks of the model
└── results/
    ├── audit_results.json        full audit record
    ├── headline.json             headline numbers (seal values in the root README)
    ├── trajectory_summary.json   trajectory diagnostics
    ├── trajectory_dt0.002.csv    reference trajectory
    ├── dt_convergence.csv        dt-convergence table
    └── run.log                   run record
```

## Run

```bash
cd research/phi_point_vortex

# unit tests (8)
python -m unittest discover -s tests -v

# regenerate the audit into the default results/ folder
python run_audit.py

# write a separate copy without touching committed results
python run_audit.py --output results_repro
```

`run_audit.py` also accepts `--upstream-json PATH` to compare its trajectory
against an external upstream summary when that file exists; the comparison is
skipped silently when the path is absent.

Requires Python 3.10+ and `numpy`.

## Headline results (`results/headline.json`)

| Quantity | Value |
|---|---:|
| Golden ratio φ | 1.618033988749895 |
| Reference singular values, cubic vs direct (max rel. deviation) | 1.90e-13 |
| τ_φ (model time) | 365.79229229212825 |
| τ_φ (turnovers) | 152.4157902758726 |
| Trajectory frequency, R₂ vs ρ | 4.958333333333333 (both) |
| Zero-drift identity, max rel. residual | 1.73e-16 |
| dt convergence (max \|ΔR₁\|, \|ΔR₂\|) | 1.54e-3 / 1.28e-3 |

## What the tests cover

- φ algebraic identities;
- the zero-drift identity and the symmetric family residual;
- Cassini certificates over the asymmetric table rows;
- dominant frequencies and the direct linearization spectrum;
- trajectory integration and lifetime in turnovers;
- kinetic energy proxy bounds.

## Scope

This package validates the point-vortex arithmetic and its reproducibility. It
is **not** a model of the tornado itself and does not reproduce the monograph's
2D trajectory as a physical solution of Navier–Stokes; it is one independent
check of the geometric idea the seed is based on.
