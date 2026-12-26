# tasks/full_functions/ — full derived-function suite

Every derived diagnostic of the coupled snapshot, computed once and archived with its fields.

Part of the ensemble of [`tasks/`](../README.md); the canonical home of the final formulas is [`../../lab/`](../../lab/README.md).

## What this code is and what it computes

Runs the full derived-function suite on the coupled moist snapshot (r2_moore_moist_fields.npz + the observed sounding): vorticity, helicity, divergence, pressure and thermal diagnostics, the matrix-layer cross-checks against operators.py. The scalars go to full_functions.json, the archived fields to full_functions.npz.

## Where it runs

Pipeline blocks: **full_functions**.

```bash
python tasks/pipeline/pipeline.py --only full_functions
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`full_functions.json`](results/full_functions.json) | 3.8 KB | committed protocol |

## Source

[`full_functions.py`](full_functions.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
