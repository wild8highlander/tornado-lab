# tasks/needles/ — needle antenna: grid runs and aperture ladder (2.3b)

Single-grid needle runs plus the aperture ladder: how needle signatures scale with the grid.

> **Frozen task** of the legacy ensemble. The canonical home of the final
> formulas is [`../../lab/`](../../lab/README.md); this folder is reference
> material kept runnable. The tasks-wide policy lives in
> [`../README.md`](../README.md).

## What this code is and what it computes

Couples the needle model to the atmospheric FV branch (trilinear weights), runs the single-grid needle experiment and the aperture ladder (12/24): aperture significance statistics, preflight checks and the bias/aperture verdicts. Arrays are archived as npz next to the protocols.

## Where it runs

Pipeline blocks: **needles (2.3b) · needle_preflight**.

```bash
python tasks/pipeline/pipeline.py --only needles
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`needle_ladder.json`](results/needle_ladder.json) | 31.0 KB | Needle antenna aperture ladder 48 -> 96 |
| [`needle_preflight.json`](results/needle_preflight.json) | 831 B | committed protocol |
| [`needles.json`](results/needles.json) | 13.1 KB | Needle antenna lattice along the vortex trunk |

## Source

[`needles.py`](needles.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
