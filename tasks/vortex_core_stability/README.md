# tasks/vortex_core_stability/ — vortex-core stability certificate

Rayleigh discriminant and modal closure rates for the vortex core, with the damping sweep.

Part of the ensemble of [`tasks/`](../README.md); the canonical home of the final formulas is [`../../lab/`](../../lab/README.md).

## What this code is and what it computes

The vortex-core stability certificate: Rayleigh discriminant profiles for the Rankine / Lamb–Oseen families, the modal growth rates under a common damping sweep, and the closure rates used by the lattice-eigen block. The canonical committed protocol is lab/data/vortex_core.json (an anchor of the master equation); vortex_core_sweep.json keeps the damping sweep summary here.

## Where it runs

Pipeline blocks: **vortex_core · (closure rates reused by lattice_eigen)**.

```bash
python tasks/pipeline/pipeline.py --only vortex_core
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`vortex_core.json`](results/vortex_core.json) | 4.8 KB | committed protocol |
| [`vortex_core_sweep.json`](results/vortex_core_sweep.json) | 1.8 KB | committed protocol |

## Source

[`vortex_core_stability.py`](vortex_core_stability.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
