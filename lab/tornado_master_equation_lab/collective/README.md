# collective.py — the collective/regional/natural runs

Runs the wall-network model in three site classes (network feedback, natural, regional) and writes the three frame protocols.

## What it computes

- three 960-step runs: network (feedback on), natural (feedback off), regional
- per-frame site samples and relative balance
- network.json, natural.json, regional.json

## Run

```bash
# from lab/tornado_master_equation_lab/
python3 collective/collective.py
```

## Committed results

`results/natural.json` — the protocol of the committed run; [`panel.html`](panel.html) visualises it offline.
