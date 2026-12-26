# tasks/needle_derivation/ — analytic derivation and inevitability audit

Derives the needle construction analytically and audits its inevitability on the aperture ladder.

Part of the ensemble of [`tasks/`](../README.md); the canonical home of the final formulas is [`../../lab/`](../../lab/README.md).

## What this code is and what it computes

The analytic counterpart of the needle runs: derives the needle construction from the committed aperture data and runs the inevitability audit across the ladder — the reconstruction error at 60 m and the per-rung verdicts that decide whether the needle signature is a grid artefact or a robust structure.

## Where it runs

Pipeline blocks: **needle_derivation**.

```bash
python tasks/pipeline/pipeline.py --only needle_derivation
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`needle_derivation.json`](results/needle_derivation.json) | 20.9 KB | Analytic derivation and inevitability audit |

## Source

[`needle_derivation.py`](needle_derivation.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
