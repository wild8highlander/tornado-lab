# wall_network.py — the wall-network experiment

Runs the two-layer wall-face network model, renders the network viewer and writes the committed wall-network protocol.

## What it computes

- 960-step wall-network run with the feedback model
- wall-face series and markers
- wall_network.json + the offline HTML viewer

## Run

```bash
# from lab/tornado_master_equation_lab/
python3 wall_network/wall_network.py
```

## Committed results

`results/wall_network.json` — the protocol of the committed run; [`panel.html`](panel.html) visualises it offline.
