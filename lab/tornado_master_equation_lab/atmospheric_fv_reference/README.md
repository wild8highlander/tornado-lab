# atmospheric_fv_reference.py — dry finite-volume reference for the browser port

Advances a deterministic perturbed state two RK2 steps on the dry five-component core and writes the reference the browser port is verified against.

## What it computes

- two RK2 steps of the dry finite-volume core
- diagnostics plus sampled conservative values
- app/src/physics/atmospheric_fv.reference.ts + the JSON copy

## Run

```bash
# from lab/tornado_master_equation_lab/
python3 atmospheric_fv_reference/atmospheric_fv_reference.py
```

## Committed results

`results/atmospheric_fv_reference.json` — the protocol of the committed run; [`panel.html`](panel.html) visualises it offline.
