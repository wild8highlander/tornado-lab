# tasks/radial_fit/ — generalized radial profile fit

Fits the generalized profile (α, β, modes) to the storm-centred Doppler envelope; cyclostrophic Δp; funnel radius; EF catalog.

> **Frozen task** of the legacy ensemble. The canonical home of the final
> formulas is [`../../lab/`](../../lab/README.md); this folder is reference
> material kept runnable. The tasks-wide policy lives in
> [`../README.md`](../README.md).

## What this code is and what it computes

Fits the generalized tangential profile V(r) = V_m·(1+α/β)·x^α / (1 + (α/β)·x^(α+β)) to a storm-centred radial envelope built from the radar polar field (sweep 1), then closes the chain: cyclostrophic pressure deficit at the centre and at R_m, the condensation-funnel radius from the dewpoint closure, and the comparison against the SPC EF catalog. The canonical committed protocol lives in lab/data/radial_fit.json (an anchor of the master equation).

## Where it runs

Pipeline blocks: **radial_fit**.

```bash
python tasks/pipeline/pipeline.py --only radial_fit
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`radial_fit_demo.json`](results/radial_fit_demo.json) | 1.0 KB | Generalized radial profile fit from the KTLX Doppler snapshot — demo run |

## Source

[`radial_fit.py`](radial_fit.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
