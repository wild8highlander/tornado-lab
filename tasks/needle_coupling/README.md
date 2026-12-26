# tasks/needle_coupling/ — divergence-free needle coupling to the FV branch (2.4)

Grid-filtered, divergence-free needle perturbations injected into the atmospheric branch.

> **Frozen task** of the legacy ensemble. The canonical home of the final
> formulas is [`../../lab/`](../../lab/README.md); this folder is reference
> material kept runnable. The tasks-wide policy lives in
> [`../README.md`](../README.md).

## What this code is and what it computes

Maps the needle dimensions into the atmospheric FV grid and injects divergence-free, grid-filtered needle perturbations, then compares the perturbed and unperturbed branches (atmospheric_needle_comparison.json): the response of the physical atmosphere to the needle structure.

## Where it runs

Pipeline blocks: **needle_coupling (2.4)**.

```bash
python tasks/pipeline/pipeline.py --only needle_coupling
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`atmospheric_needle_comparison.json`](results/atmospheric_needle_comparison.json) | 140.5 KB | Filtered divergence-free mixed-needle perturbations in atmospheric FV |

## Source

[`needle_coupling.py`](needle_coupling.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
