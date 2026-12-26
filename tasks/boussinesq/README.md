# tasks/boussinesq/ — buoyancy extension with Smagorinsky LES

Boussinesq buoyancy branch of the tornado solver with a constant-Cs Smagorinsky LES closure.

> **Frozen task** of the legacy ensemble. The canonical home of the final
> formulas is [`../../lab/`](../../lab/README.md); this folder is reference
> material kept runnable. The tasks-wide policy lives in
> [`../README.md`](../README.md).

## What this code is and what it computes

The Boussinesq extension of the spectral branch: buoyancy variable b, stratified warm-core setups and a constant-Smagorinsky LES closure on top of the same pseudo-spectral core. The block studies sweep grids and time steps (grid/dt sensitivity CSVs) and run the LES on/off and LES resolution campaigns. boussinesq_reference_fields.npz keeps the reference fields other blocks reuse.

## Where it runs

Pipeline blocks: **boussinesq_studies · les_studies**.

```bash
python tasks/pipeline/pipeline.py --only boussinesq_studies
python tasks/pipeline/pipeline.py --only les_studies
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`boussinesq_dt_sensitivity.csv`](results/boussinesq_dt_sensitivity.csv) | 1.1 KB | committed table of the study |
| [`boussinesq_grid_sensitivity.csv`](results/boussinesq_grid_sensitivity.csv) | 1.4 KB | committed table of the study |
| [`boussinesq_sensitivity.json`](results/boussinesq_sensitivity.json) | 6.4 KB | committed protocol |
| [`les_dt_sensitivity.csv`](results/les_dt_sensitivity.csv) | 1.4 KB | committed table of the study |
| [`les_grid_sensitivity.csv`](results/les_grid_sensitivity.csv) | 1.7 KB | committed table of the study |
| [`les_studies.json`](results/les_studies.json) | 11.6 KB | committed protocol |

## Source

[`boussinesq.py`](boussinesq.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
