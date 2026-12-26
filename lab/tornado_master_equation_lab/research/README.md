# research.py — the full research sweep of the conical master formula

Compares three trunk configurations (bare cylinder, cone + lateral cylinder, full counterflow with needles) and runs the twist-angle sensitivity sweep around π/30 and π/1200.

## What it computes

- cone + lateral-cylinder + piercing-cylinder configurations
- needle parabolic lift trajectories and twist angles
- twist-angle sensitivity sweep and the monotone-response check
- figures 01–03 and the research protocol

## Run

```bash
# from lab/tornado_master_equation_lab/
python3 research/research.py
```

## Committed results

`results/research_protocol.json` — the protocol of the committed run; [`panel.html`](panel.html) visualises it offline.
