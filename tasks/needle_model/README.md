# tasks/needle_model/ — reduced-order vortex-filament model

Three coexisting needle classes as regularized Biot–Savart filaments (dimensionless research model).

> **Frozen task** of the legacy ensemble. The canonical home of the final
> formulas is [`../../lab/`](../../lab/README.md); this folder is reference
> material kept runnable. The tasks-wide policy lives in
> [`../README.md`](../README.md).

## What this code is and what it computes

A Lagrangian regularized Biot–Savart research model for three needle classes (axial, transverse, Kelvin-modulated loops): NeedleConfig geometry, circulation parameters, filament/loop discretisation and the velocity-field machinery the needle blocks consume. Dimensionless unless an explicit SI mapping is supplied — explicitly not a replacement for the Navier–Stokes solvers.

## Where it runs

Pipeline blocks: **needle_ensemble (2.3a) · needles (2.3b) · needle_derivation (2.3c)**.

```bash
no standalone CLI — consumed by the needle blocks
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`needle_ensemble.json`](results/needle_ensemble.json) | 15.4 KB | Mixed vortex-needle ensemble |

## Source

[`needle_model.py`](needle_model.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
