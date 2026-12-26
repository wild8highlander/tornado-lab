# boundary_birth.py — the boundary-birth experiment

Tracks the birth of the lateral boundary layer on the trunk and renders the offline viewer.

## What it computes

- boundary-layer birth frames on the trunk
- per-frame largest-patch and swirl statistics
- boundary_birth.json + the offline HTML viewer

## Run

```bash
# from lab/tornado_master_equation_lab/
python3 boundary_birth/boundary_birth.py
```

## Committed results

`results/boundary_birth.json` — the protocol of the committed run; [`panel.html`](panel.html) visualises it offline.
