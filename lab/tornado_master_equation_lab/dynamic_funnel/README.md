# dynamic_funnel.py — the dynamic funnel experiment

Evolves the funnel radius R_funnel(z, t) through the condensation couple and renders the offline viewer.

## What it computes

- dynamic funnel radius frames
- funnel edge vs the condensation couple
- dynamic_funnel.json + the offline HTML viewer

## Run

```bash
# from lab/tornado_master_equation_lab/
python3 dynamic_funnel/dynamic_funnel.py
```

## Committed results

`results/dynamic_funnel.json` — the protocol of the committed run; [`panel.html`](panel.html) visualises it offline.
