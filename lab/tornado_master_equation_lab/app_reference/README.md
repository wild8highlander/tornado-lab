# app_reference.py — reference values for the browser twin

Evaluates the SI conical master subsystem for the default control vector and variant cases, and writes the committed reference for the browser port app/src/physics/masterEquation.ts.

## What it computes

- SI conical master values for the default control vector
- variant cases used by the browser self-test
- app/src/physics/master_equation.reference.ts + the JSON copy

## Run

```bash
# from lab/tornado_master_equation_lab/
python3 app_reference/app_reference.py
```

## Committed results

`results/app_reference.json` — the protocol of the committed run; [`panel.html`](panel.html) visualises it offline.
