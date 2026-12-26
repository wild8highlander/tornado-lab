# cascade.py — the cascade experiment

Runs the cascade configuration set and renders the offline viewer of the cascade frames.

## What it computes

- cascade cases per UTC stamp
- per-case frame statistics
- cascade.json + the offline HTML viewer

## Run

```bash
# from lab/tornado_master_equation_lab/
python3 cascade/cascade.py
```

## Committed results

`results/cascade.json` — the protocol of the committed run; [`panel.html`](panel.html) visualises it offline.
