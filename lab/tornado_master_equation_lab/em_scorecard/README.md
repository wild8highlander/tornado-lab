# em_scorecard.py — EM diagnostics and the empirical scorecard

Computes the electromagnetic diagnostic layer (E/B fields of the charged trunk) and scores the model against published empirical tornado ranges.

## What it computes

- peak electric field |E| and magnetic |B_z| on the axis
- electric-to-pressure force ratio
- empirical scorecard: model value vs published empirical range per metric
- figure 10 and the EM scorecard protocol

## Run

```bash
# from lab/tornado_master_equation_lab/
python3 em_scorecard/em_scorecard.py
```

## Committed results

`results/em_scorecard_protocol.json` — the protocol of the committed run; [`panel.html`](panel.html) visualises it offline.
