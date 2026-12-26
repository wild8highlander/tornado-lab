# tasks/forward_operator/ — radar forward operator and comparability flips (R3)

Makes model and observation the same SI quantity on the same grid: beam geometry, radial projection, Nyquist folding.

> **Frozen task** of the legacy ensemble. The canonical home of the final
> formulas is [`../../lab/`](../../lab/README.md); this folder is reference
> material kept runnable. The tasks-wide policy lives in
> [`../README.md`](../README.md).

## What this code is and what it computes

Implements the beam-geometry sampling operator (standard NEXRAD 4/3-earth model), the radial projection v_r = u_e·sin(az)·cos(el) + …, Nyquist folding with the same per-ray limits the observed gates carry, and the common-grid azimuthal shear. With it, every model-observation pair becomes comparable; the comparability flips report which pairs pass. unified_invariants.json fixes the cross-branch invariants of the same protocol.

## Where it runs

Pipeline blocks: **unified_moore · r2_r3 (flips) · r4_harness · needle/coupling blocks (pair protocol)**.

```bash
no standalone CLI — runs inside the pipeline coupling blocks
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`unified_invariants.json`](results/unified_invariants.json) | 3.5 KB | committed protocol |
| [`unified_moore.json`](results/unified_moore.json) | 1.7 MB | committed protocol |

## Source

[`forward_operator.py`](forward_operator.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
