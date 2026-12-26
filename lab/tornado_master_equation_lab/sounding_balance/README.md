# sounding_balance.py — steady momentum balance on the observed sounding

Solves the steady (r, z) momentum balance on a fixed wind field from the observed sounding for several pressure-deficit variants.

## What it computes

- steady (r, z) momentum balance per pressure variant
- radial and vertical force decomposition on the Moore sounding wind
- the sounding-balance protocol

## Run

```bash
# from lab/tornado_master_equation_lab/
python3 sounding_balance/sounding_balance.py
```

## Committed results

`results/sounding_balance.json` — the protocol of the committed run; [`panel.html`](panel.html) visualises it offline.
