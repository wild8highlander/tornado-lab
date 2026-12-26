# debris_lift.py — debris cloud, viscosity, forces and throat thinning

Parameterizes particle lift, effective suspension viscosity (Einstein-type correction), lift force and lower-trunk thinning for the coupled trunk.

## What it computes

- debris cloud concentration C_dust(r,z)
- effective suspension viscosity and particle lift force
- throat thinning of the lower trunk
- figure 07 and the debris-lift protocol

## Run

```bash
# from lab/tornado_master_equation_lab/
python3 debris_lift/debris_lift.py
```

## Committed results

`results/debris_lift_protocol.json` — the protocol of the committed run; [`panel.html`](panel.html) visualises it offline.
