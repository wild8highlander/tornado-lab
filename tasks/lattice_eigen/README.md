# tasks/lattice_eigen/ — linearized-Euler eigenproblem (2.10)

Linearized-Euler eigenproblem on the assembled lattice with the vortex-core closure rates.

> **Frozen task** of the legacy ensemble. The canonical home of the final
> formulas is [`../../lab/`](../../lab/README.md); this folder is reference
> material kept runnable. The tasks-wide policy lives in
> [`../README.md`](../README.md).

## What this code is and what it computes

Solves the linearized-Euler eigenproblem on the LatticeMatrix operator: abscissa (max real eigenvalue), control norms and the decided agreements, with closure rates handed over from the vortex-core certificate (or its committed protocol on isolated --only runs). This is the last numerical block before the master assembly.

## Where it runs

Pipeline blocks: **lattice_eigen (2.10)**.

```bash
python tasks/pipeline/pipeline.py --only lattice_eigen
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`lattice_eigen.json`](results/lattice_eigen.json) | 23.1 KB | committed protocol |

## Source

[`lattice_eigen.py`](lattice_eigen.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
