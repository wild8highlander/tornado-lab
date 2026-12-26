# tasks/operators/ — sparse matrix operator layer

Assembles the repository's difference coefficients into sparse matrices: face gradient/divergence pair, Kronecker Laplacian, pinned Poisson.

> **Frozen task** of the legacy ensemble. The canonical home of the final
> formulas is [`../../lab/`](../../lab/README.md); this folder is reference
> material kept runnable. The tasks-wide policy lives in
> [`../README.md`](../README.md).

## What this code is and what it computes

The numerics that make the observation coupling *computable*: for each axis a sparse (n+1)×n matrix G maps cell-centred values to face-normal differences (closed boundary rows); the conservative finite-volume divergence of a face flux is exactly −Gᵀ; the Kronecker-assembled Laplacian is div∘grad = −Σ GᵀG (negative semidefinite); the adjoint identity Σφ·div(Gφ) = −Σ|Gφ|² is exact; Poisson solves use a pinned symmetric system. No numerical method is imported — every entry is a coefficient the repository already uses.

## Where it runs

Pipeline blocks: **full_functions (2.1) · lattice (2.2)**.

```bash
no standalone CLI — consumed by full_functions and lattice blocks
```

## Results — committed run artifacts (`results/`)

| File | Size | What it is |
|---|---|---|
| [`operators_run.json`](results/operators_run.json) | 1.3 KB | Sparse operator layer — demo run |

## Source

[`operators.py`](operators.py) — the module docstring is the full specification; the panel [`panel.html`](panel.html) shows the same numbers visually.
