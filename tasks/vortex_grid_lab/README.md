# tasks/vortex_grid_lab/ — periodic-grid discretization laboratory (2.5) and the R4 harness

FD2/FD4/Fourier benchmark laboratory, MAC projection, stretch identity — plus the R4 convergence/sensitivity policy.

> **Frozen task** of the legacy ensemble. The canonical home of the final
> formulas is [`../../lab/`](../../lab/README.md); this folder is reference
> material kept runnable. The tasks-wide policy lives in
> [`../README.md`](../README.md).

## What this code is and what it computes

Two roles. (a) grid_lab (2.5): benchmarks the discrete operators (FD2/FD4/Fourier advection), the MAC projection and the grid-stretch identity across resolutions — the committed benchmark.json. (b) The R4 harness: grid ladder, dt refinement, seed ensemble and Coriolis control for the coupled configuration, with per-case caches (r4_cache/) and the r4_sensitivity.json policy summary.

## Where it runs

Pipeline blocks: **grid_lab (2.5) · r4_harness (R4)**.

```bash
python tasks/pipeline/pipeline.py --only grid_lab
python tasks/pipeline/pipeline.py --only r4_harness
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`benchmark.json`](results/benchmark.json) | 3.3 KB | committed protocol |
| [`r4_cache/dt_32_x0.5.json`](results/r4_cache/dt_32_x0.5.json) | 1.8 KB | committed protocol |
| [`r4_cache/grid_24.json`](results/r4_cache/grid_24.json) | 1.8 KB | committed protocol |
| [`r4_cache/grid_32.json`](results/r4_cache/grid_32.json) | 1.8 KB | committed protocol |
| [`r4_cache/norot_32.json`](results/r4_cache/norot_32.json) | 1.7 KB | committed protocol |
| [`r4_cache/seed_32_plus0p90.json`](results/r4_cache/seed_32_plus0p90.json) | 1.8 KB | committed protocol |
| [`r4_cache/seed_32_plus1p10.json`](results/r4_cache/seed_32_plus1p10.json) | 1.8 KB | committed protocol |
| [`r4_sensitivity.json`](results/r4_sensitivity.json) | 19.3 KB | committed protocol |

## Source

[`vortex_grid_lab.py`](vortex_grid_lab.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
