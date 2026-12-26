# tasks/compressible/ — conservative compressible ideal gas

Compressible DNS/LES branch: conservative ideal-gas equations on the same box.

> **Frozen task** of the legacy ensemble. The canonical home of the final
> formulas is [`../../lab/`](../../lab/README.md); this folder is reference
> material kept runnable. The tasks-wide policy lives in
> [`../README.md`](../README.md).

## What this code is and what it computes

The conservative compressible branch (ideal gas, Rusanov face fluxes): DNS/LES pairs, resolution and time-step convergence studies. It reuses the spectral grid machinery of solver.py and the Boussinesq initialisation, and writes compressible fields (npz) used downstream.

## Where it runs

Pipeline blocks: **compressible_studies**.

```bash
python tasks/pipeline/pipeline.py --only compressible_studies
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`compressible_resolution.csv`](results/compressible_resolution.csv) | 2.1 KB | committed table of the study |
| [`compressible_studies.json`](results/compressible_studies.json) | 12.5 KB | committed protocol |
| [`compressible_timestep.csv`](results/compressible_timestep.csv) | 1.6 KB | committed table of the study |

## Source

[`compressible.py`](compressible.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
