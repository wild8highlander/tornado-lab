# tasks/solver/ — pseudo-spectral Navier–Stokes with the Phase-Gyre control

The core solver branch: a φ-seed tornado on a periodic box driven by the Phase-Gyre Bθ control.

> **Frozen task** of the legacy ensemble. The canonical home of the final
> formulas is [`../../lab/`](../../lab/README.md); this folder is reference
> material kept runnable. The tasks-wide policy lives in
> [`../README.md`](../README.md).

## What this code is and what it computes

Pseudo-spectral incompressible Navier–Stokes on a periodic box (SpectralGrid + TornadoSimulation): the initial field is the repository's φ-seed, and the forcing is the Phase-Gyre control — a boundary-driven Bθ kick applied with the Fibonacci schedule (13, 13, 21, 21). The module also hosts the validation workloads of the ensemble: the acoustic pulse, the wall Couette check, the zero-radial-velocity seed experiment, the moving-lid Couette and radial-control cases, and the boundary/ghost-cell comparison studies. Every number it produces is an exact numerical trace of the applied formulas, not a fit.

## Where it runs

Pipeline blocks: **gyre_experiment · validation1 · validation2 · dynamics_studies**.

```bash
python tasks/pipeline/pipeline.py --only gyre_experiment
python tasks/pipeline/pipeline.py --only validation1,validation2,dynamics_studies
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`acoustic_n48_a0.25_bFalse.json`](results/acoustic_n48_a0.25_bFalse.json) | 1.0 KB | committed protocol |
| [`acoustic_n48_a0.25_bTrue.json`](results/acoustic_n48_a0.25_bTrue.json) | 1.0 KB | committed protocol |
| [`acoustic_n48_a1.0_bFalse.json`](results/acoustic_n48_a1.0_bFalse.json) | 1.0 KB | committed protocol |
| [`acoustic_n48_a1.0_bTrue.json`](results/acoustic_n48_a1.0_bTrue.json) | 1.0 KB | committed protocol |
| [`acoustic_n96_a0.25_bFalse.json`](results/acoustic_n96_a0.25_bFalse.json) | 1.0 KB | committed protocol |
| [`acoustic_n96_a0.25_bTrue.json`](results/acoustic_n96_a0.25_bTrue.json) | 1.0 KB | committed protocol |
| [`acoustic_n96_a1.0_bFalse.json`](results/acoustic_n96_a1.0_bFalse.json) | 1.0 KB | committed protocol |
| [`acoustic_n96_a1.0_bTrue.json`](results/acoustic_n96_a1.0_bTrue.json) | 1.0 KB | committed protocol |
| [`couette_n16.json`](results/couette_n16.json) | 1.9 KB | committed protocol |
| [`couette_n32.json`](results/couette_n32.json) | 3.0 KB | committed protocol |
| [`dynamics_studies.json`](results/dynamics_studies.json) | 11.2 KB | Atmospheric dynamics: characteristic boundaries, wall stress, emergent-flow diagnostics |
| [`experiment.csv`](results/experiment.csv) | 7.3 KB | committed table of the study |
| [`experiment.json`](results/experiment.json) | 40.9 KB | committed protocol |
| [`experiment_baseline.csv`](results/experiment_baseline.csv) | 5.2 KB | committed table of the study |
| [`validation1.json`](results/validation1.json) | 3.7 KB | committed protocol |
| [`validation2.json`](results/validation2.json) | 20.4 KB | committed protocol |
| [`validation2_radial.json`](results/validation2_radial.json) | 2.0 KB | committed protocol |

## Source

[`solver.py`](solver.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
