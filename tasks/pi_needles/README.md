# tasks/pi_needles/ — Π-needle stabilizer certificate

Deterministic identity suite for the Π-needle Goldstone-mode stabilizer.

Part of the ensemble of [`tasks/`](../README.md); the canonical home of the final formulas is [`../../lab/`](../../lab/README.md).

## What this code is and what it computes

The Π-needle antenna certificate: a deterministic identity suite built from r2_seed.json and the unified protocols (the acoustic n48/n96 sweep cases live here in results/). The canonical committed protocol is lab/data/pi_antenna.json, an anchor of the master equation.

## Where it runs

Pipeline blocks: **pi_needles**.

```bash
python tasks/pipeline/pipeline.py --only pi_needles
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`pi_antenna.json`](results/pi_antenna.json) | 3.6 KB | committed protocol |
| [`pi_antenna_report.md`](results/pi_antenna_report.md) | 5.8 KB | pi_antenna_report.md |

## Source

[`pi_needles.py`](pi_needles.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
