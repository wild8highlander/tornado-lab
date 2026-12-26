# tasks/needle_model/ — reduced-order vortex-filament model

Three coexisting needle classes as regularized Biot–Savart filaments (dimensionless research model).

Part of the ensemble of [`tasks/`](../README.md); the canonical home of the final formulas is [`../../lab/`](../../lab/README.md).

## What this code is and what it computes

A Lagrangian regularized Biot–Savart research model for three needle classes (axial, transverse, Kelvin-modulated loops): NeedleConfig geometry, circulation parameters, filament/loop discretisation and the velocity-field machinery the needle blocks consume. Dimensionless unless an explicit SI mapping is supplied — explicitly not a replacement for the Navier–Stokes solvers.

## Where it runs

Pipeline blocks: **needle_ensemble · needles · needle_derivation**.

```bash
no standalone CLI — consumed by the needle blocks
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`needle_ensemble.json`](results/needle_ensemble.json) | 12.6 KB | Mixed vortex-needle ensemble |

## Source

[`needle_model.py`](needle_model.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
