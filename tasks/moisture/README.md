# tasks/moisture/ — observed-moisture extension of the SI branch

Conserved vapour tracer, saturation diagnostics and storm-relative ambient wind from the committed columns.

> **Frozen task** of the legacy ensemble. The canonical home of the final
> formulas is [`../../lab/`](../../lab/README.md); this folder is reference
> material kept runnable. The tasks-wide policy lives in
> [`../README.md`](../README.md).

## What this code is and what it computes

Moist extension of atmospheric_fv: the observed water vapour r_v(z) is carried as the conservative tracer ρ·r_v with the same first-order upwind face fluxes as momentum; relative humidity is the committed rh_percent column (RH = r_v/r_vs by definition); no saturation-vapour-pressure or latent-heat formula is invented — phase changes are not computed. Adds the storm-relative ambient wind from the observed environment. The demo run checks tracer conservation over steps.

## Where it runs

Pipeline blocks: **r2_r3 (coupled moist run) · unified_moore (moist branch) · console moist lane**.

```bash
no standalone CLI — runs inside the pipeline coupling blocks
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`moisture_run.json`](results/moisture_run.json) | 1.1 KB | Observed-moisture SI finite volume — demo run |

## Source

[`moisture.py`](moisture.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
