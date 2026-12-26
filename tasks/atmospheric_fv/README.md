# tasks/atmospheric_fv/ — SI finite-volume atmosphere

SI finite-volume atmospheric branch with well-balanced hydrostatics and the observed sounding.

> **Frozen task** of the legacy ensemble. The canonical home of the final
> formulas is [`../../lab/`](../../lab/README.md); this folder is reference
> material kept runnable. The tasks-wide policy lives in
> [`../README.md`](../README.md).

## What this code is and what it computes

A finite-volume atmospheric branch in true SI units: cell-centred (nx, ny, nz) grid, hydrostatic well-balanced base state (p = ρRT, dp/dz = −ρg), Rusanov face fluxes, characteristic top boundary, Coriolis, and the observed Moore-2013 sounding as the environment (load_sounding_profile). It is the substrate for the moisture, needle-coupling, lattice and tornado-state modules — everything that needs a physical atmosphere instead of a spectral toy box.

## Where it runs

Pipeline blocks: **atmospheric_studies · (substrate for needle_coupling, tornado_state, lattice, moisture, needles)**.

```bash
python tasks/pipeline/pipeline.py --only atmospheric_studies
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`atmospheric_studies.json`](results/atmospheric_studies.json) | 11.2 KB | committed protocol |

## Source

[`atmospheric_fv.py`](atmospheric_fv.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
