# radar_abscissa.py — radar-profile abscissa retention

Checks that the growth-rate abscissa σ_max is retained on radar-style (r, z) profiles, from synthetic envelopes or any real DOW/RaXPol CSV.

## What it computes

- abscissa σ_max on the envelope of each profile
- synthetic Spencer-like and El-Reno-like envelopes (or --csv input)
- figure 14 and the radar-abscissa protocol

## Run

```bash
# from lab/tornado_master_equation_lab/
python3 radar_abscissa/radar_abscissa.py [--csv data/your_file.csv]
```

## Committed results

`results/radar_abscissa_protocol.json` — the protocol of the committed run; [`panel.html`](panel.html) visualises it offline.
