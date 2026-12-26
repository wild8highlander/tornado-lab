# tasks/moving_frame/ — storm-relative moving frame (milestone R2)

Anchors the 6 km model box to the SPC tornado track and computes the storm-relative inflow.

> **Frozen task** of the legacy ensemble. The canonical home of the final
> formulas is [`../../lab/`](../../lab/README.md); this folder is reference
> material kept runnable. The tasks-wide policy lives in
> [`../README.md`](../README.md).

## What this code is and what it computes

Everything consumes committed files only: the SPC whole-track geometry and timing, the two NCEI county segments (event end time), the track-anchored KTLX velocity couplet and the observed environment wind. The module computes the frame velocity vector, the time alignment between SPC labels and the radar volume window (computed, not assumed), and the radar-anchored vortex seed rotated into the track frame and bounded by the radar-derived velocity estimate.

## Where it runs

Pipeline blocks: **r2_r3 (r2_seed.json) · unified_moore (frame transform)**.

```bash
no standalone CLI — runs inside the pipeline coupling blocks
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`r2_seed.json`](results/r2_seed.json) | 7.2 KB | Observation-anchored vortex seed and storm-relative moving frame (Moore 2013) |

## Source

[`moving_frame.py`](moving_frame.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
