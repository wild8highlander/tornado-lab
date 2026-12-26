# resolved_needles.py — resolved needles experiment

Runs the needle-resolved configuration and renders the offline viewer of the needle frames.

## What it computes

- needle-resolved trunk frames
- per-frame needle statistics
- resolved_needles.json + the offline HTML viewer

## Run

```bash
# from lab/tornado_master_equation_lab/
python3 resolved_needles/resolved_needles.py
```

## Committed results

`results/resolved_needles.json` — the protocol of the committed run; [`panel.html`](panel.html) visualises it offline.
