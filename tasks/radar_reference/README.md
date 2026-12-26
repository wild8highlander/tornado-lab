# tasks/radar_reference/ — observed radar/track reference quantities

The observational half of the comparability protocol: SI quantities on the radar's own polar geometry.

> **Frozen task** of the legacy ensemble. The canonical home of the final
> formulas is [`../../lab/`](../../lab/README.md); this folder is reference
> material kept runnable. The tasks-wide policy lives in
> [`../README.md`](../README.md).

## What this code is and what it computes

Reads the committed KTLX 2013-05-20 low-sweep volume (Py-ART-style masks, sweep 0 has zero valid velocity gates so velocity analysis uses sweep 1) and the SPC track, and derives SI quantities on the radar's polar geometry: range-gated velocity couplets, anchor geometry, ground-position metrics. No model data are used. Nyquist folding is flagged, never silently dealiased.

## Where it runs

Pipeline blocks: **unified_moore (radar pair protocol R1) · r2_r3 · radial_fit · r4_harness**.

```bash
no standalone CLI — runs inside the pipeline coupling blocks
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`unified_radar_pairs.json`](results/unified_radar_pairs.json) | 5.7 KB | committed protocol |

## Source

[`radar_reference.py`](radar_reference.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
