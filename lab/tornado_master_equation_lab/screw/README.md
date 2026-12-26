# screw.py — the controlled screw sweep and trajectory viewer

Runs the controlled mass-flux, particle-tracking, momentum-exchange and cone-mode sweeps, and renders the offline trajectory viewer.

## What it computes

- mass-flux control: raw vs corrected divergence
- 12 s particle tracking: turns, rise, pitch, angular-momentum drift
- debris–air momentum exchange at h = −1, 0, +1
- cone-mode sweep (cylinder / linear / smooth_tanh) and the grid ladder
- screw_protocol.json + screw_paths.html

## Run

```bash
# from lab/tornado_master_equation_lab/
python3 screw/screw.py
```

## Committed results

`results/screw_protocol.json` — the protocol of the committed run; [`panel.html`](panel.html) visualises it offline.
