# tasks/sounding/ — observed Moore-2013 soundings (Norman OUN 72357)

Access layer for the two committed observed soundings (12 and 18 UTC, 20 May 2013).

> **Frozen task** of the legacy ensemble. The canonical home of the final
> formulas is [`../../lab/`](../../lab/README.md); this folder is reference
> material kept runnable. The tasks-wide policy lives in
> [`../README.md`](../README.md).

## What this code is and what it computes

Fixes the repository paths and the two observation times committed in empirical/data/curated/moore_soundings.csv and returns the observed profile dicts (height, pressure, temperature and the curated thermodynamic columns). The profile loading itself lives in atmospheric_fv.load_sounding_profile — solver and study scripts share one implementation. No synthetic profile exists in the archive.

## Where it runs

Pipeline blocks: **used by unified_moore, r2_r3, radial_fit and the console (moore preset)**.

```bash
no standalone CLI — consumed by the pipeline blocks and the console
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`sounding_run.json`](results/sounding_run.json) | 1.5 KB | Observed Moore-2013 soundings (Norman OUN 72357) — demo run |

## Source

[`sounding.py`](sounding.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
