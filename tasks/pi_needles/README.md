# tasks/pi_needles/ — Π-needle stabilizer certificate (2.7)

Deterministic identity suite for the Π-needle Goldstone-mode stabilizer.

> **Frozen task** of the legacy ensemble. The canonical home of the final
> formulas is [`../../lab/`](../../lab/README.md); this folder is reference
> material kept runnable. The tasks-wide policy lives in
> [`../README.md`](../README.md).

## What this code is and what it computes

The Π-needle antenna certificate: a deterministic identity suite built from r2_seed.json and the unified protocols (the acoustic n48/n96 sweep cases live here in results/). The canonical committed protocol is lab/data/pi_antenna.json (an anchor of the master equation); the sources listed inside the committed protocol keep their historical pre-restructure paths on purpose.

## Where it runs

Pipeline blocks: **pi_needles (2.7)**.

```bash
python tasks/pipeline/pipeline.py --only pi_needles
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`pi_antenna.json`](results/pi_antenna.json) | 3.6 KB | committed protocol |
| [`pi_antenna_report.md`](results/pi_antenna_report.md) | 9.4 KB | pi_antenna_report.md |

## Source

[`pi_needles.py`](pi_needles.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
