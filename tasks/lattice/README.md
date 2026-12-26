# tasks/lattice/ — RHS Jacobian lattice

Semi-discrete RHS Jacobian of the atmospheric branch with an exact directional finite-difference check.

Part of the ensemble of [`tasks/`](../README.md); the canonical home of the final formulas is [`../../lab/`](../../lab/README.md).

## What this code is and what it computes

Assembles the semi-discrete RHS Jacobian of the atmospheric finite-volume branch (LatticeMatrix) and verifies it with the directional finite-difference check: J·v compared against the directional derivative of the RHS. The committed protocol reports the matrix shape, nonzeros and the relative/absolute directional errors.

## Where it runs

Pipeline blocks: **lattice · (Jacobian reused by lattice_eigen and tornado_state)**.

```bash
python tasks/pipeline/pipeline.py --only lattice
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`lattice.json`](results/lattice.json) | 447 B | committed protocol |

## Source

[`lattice.py`](lattice.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
