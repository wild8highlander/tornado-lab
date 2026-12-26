# tasks/tornado_state/ — tornado state construct, hold and spectrum (2.6)

Builds the balanced tornado state, holds it, and takes its linear spectrum; plus the stratified warm-core comparison.

> **Frozen task** of the legacy ensemble. The canonical home of the final
> formulas is [`../../lab/`](../../lab/README.md); this folder is reference
> material kept runnable. The tasks-wide policy lives in
> [`../README.md`](../README.md).

## What this code is and what it computes

Constructs the balanced tornado state on the atmospheric branch (tangential/radial/vertical structure with the observed environment), holds it against dissipation and computes the linear growth bound (k=6 spectrum). The warm-core block (T1) compares the stratified warm-core configuration against the baseline. The canonical committed protocol lives in lab/data/tornado_state.json (an anchor of the master equation; a fresh run writes this folder's copy with new wall-times).

## Where it runs

Pipeline blocks: **tornado_state (2.6) · warm_core (T1)**.

```bash
python tasks/pipeline/pipeline.py --only tornado_state,warm_core
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`tornado_state.json`](results/tornado_state.json) | 3.7 KB | committed protocol |
| [`warm_core.json`](results/warm_core.json) | 2.2 KB | committed protocol |

## Source

[`tornado_state.py`](tornado_state.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
