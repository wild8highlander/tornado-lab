# conjugate_reference.py — conjugate-operator reference for the browser twin

Evaluates the one-way operator sequence (conical base state → S_pierce + S_cyl → counter-flow diagnostics) and the divergence-free needle perturbation on the 24³ grid.

## What it computes

- one-way operator sequence for one control vector
- divergence-free needle perturbation δu = curl A
- app/src/physics/conjugate_operators.reference.ts + the JSON copy

## Run

```bash
# from lab/tornado_master_equation_lab/
python3 conjugate_reference/conjugate_reference.py
```

## Committed results

`results/conjugate_reference.json` — the protocol of the committed run; [`panel.html`](panel.html) visualises it offline.
