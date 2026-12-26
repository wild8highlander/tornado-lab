# lab_3d.py — the full 3D laboratory scene

Assembles the conical trunk, lateral cylinder, piercing cylinder, mirror hyperbolas, needles and the sparse lattice operator in one 3D scene, for two interaction regimes.

## What it computes

- mirror-hyperbola stream field Ψ_hyp = Λ(z)xy
- sparse 3N×3N lattice operator and its real spectrum
- regime A (core amplification) vs regime B (lateral drift, needle erosion)
- figures 04–06 and the 3D lab protocol

## Run

```bash
# from lab/tornado_master_equation_lab/
python3 lab_3d/lab_3d.py
```

## Committed results

`results/lab_3d_protocol.json` — the protocol of the committed run; [`panel.html`](panel.html) visualises it offline.
