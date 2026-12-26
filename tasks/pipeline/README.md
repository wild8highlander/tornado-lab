# tasks/pipeline/ — the single 26-block ensemble task

One task that runs all 26 blocks in physics order and writes each protocol next to the code that computes it.

> **Frozen task** of the legacy ensemble. The canonical home of the final
> formulas is [`../../lab/`](../../lab/README.md); this folder is reference
> material kept runnable. The tasks-wide policy lives in
> [`../README.md`](../README.md).

## What this code is and what it computes

The orchestrator of the legacy ensemble: BLOCKS lists all 26 blocks in physics order (solver branches → validation → coupling → derived layer → lattice → needles → core states → two-cylinder corkscrew → master equation), FORMULA_FAMILIES maps every applied formula to its module, and the runner writes each block protocol into the owning folder's results/ (artifacts of the lab-core anchors go to lab/data/ byte-identically). --fast writes a smoke profile into tasks/data/_fast/.

## Where it runs

Pipeline blocks: **all 26 blocks · ensemble task**.

```bash
python tasks/pipeline/pipeline.py --list
python tasks/pipeline/pipeline.py --only lattice,needle_ensemble
python tasks/pipeline/pipeline.py --fast
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`unified_results.json`](results/unified_results.json) | 5.5 KB | PHI-GYRE unified ensemble result (one task) |

## Source

[`pipeline.py`](pipeline.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
