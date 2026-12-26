# tasks/console/ — zero-framework HTTP console

One API, four physics branches: the interactive NumPy server behind the original tornado console UI.

> **Frozen task** of the legacy ensemble. The canonical home of the final
> formulas is [`../../lab/`](../../lab/README.md); this folder is reference
> material kept runnable. The tasks-wide policy lives in
> [`../README.md`](../README.md).

## What this code is and what it computes

A zero-framework HTTP server (only NumPy) exposing the four physics branches — ns (pseudo-spectral NS + Phase-Gyre), boussinesq, compressible, atmospheric_fv — plus the moist/storm-relative lane: /api/reset, /api/step, /api/state, /api/export.json, /api/health and the Moore preset. The UI in static/ is the original zero-dependency console (restored verbatim). The smoke run in results/ records the live HTTP checks.

## Where it runs

Pipeline blocks: **interactive server over the four branches**.

```bash
python tasks/console/app.py --host 127.0.0.1 --port 8000
# then open http://127.0.0.1:8000
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`console_smoke.json`](results/console_smoke.json) | 1.7 KB | HTTP console — smoke run (zero-framework server, four branches) |

## Source

[`console.py`](console.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
