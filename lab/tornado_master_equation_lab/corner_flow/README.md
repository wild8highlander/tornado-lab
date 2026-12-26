# corner_flow.py — the stretched ground-layer experiment

Compares a thin surface layer (z_trans = 20 m) on uniform vs stretched z-grids against the thick-layer baseline, with the lattice spectrum of each configuration.

## What it computes

- three configurations: thick-layer baseline, thin uniform grid, thin stretched grid
- first grid step near the ground (dz0)
- spectral abscissa σ_max per configuration
- figure 13 and the corner-flow protocol

## Run

```bash
# from lab/tornado_master_equation_lab/
python3 corner_flow/corner_flow.py
```

## Committed results

`results/corner_flow_protocol.json` — the protocol of the committed run; [`panel.html`](panel.html) visualises it offline.
