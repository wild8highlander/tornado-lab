# lab/docs/ — per-block methodology

Methodology notes for the numerical blocks (core, branches, coupling and
sections 2.1–2.11). Start with [`overview.md`](overview.md), which is the
English index of the whole extension layer: status, code, tests, protocols and
limits of each section.

| Document | Section | Topic | Language |
|---|---|---|---|
| [`overview.md`](overview.md) | 2.1–2.11 | One coherent extension layer: index of all sections | EN |
| [`numerics.md`](numerics.md) | 2.1 | Sparse matrix operator layer and full derived-function suite | EN |
| [`lattice.md`](lattice.md) | 2.2, 2.10 | Lattice matrix and linearized-Euler eigenproblem | EN |
| [`needle_model.md`](needle_model.md) | 2.3a | Reduced-order mixed vortex-needle model | RU |
| [`needles.md`](needles.md) | 2.3b, 2.3c | Needle antenna lattice and analytic derivation | EN |
| [`needle_coupling.md`](needle_coupling.md) | 2.4 | Mixed-needle coupling with the atmospheric FV branch | RU |
| [`grid_lab.md`](grid_lab.md) | 2.5 | Spatial-discretization laboratory | RU |
| [`tornado.md`](tornado.md) | 2.6 | Tornado construction set (balanced states on the lattice) | EN |
| [`pi_needles.md`](pi_needles.md) | 2.7 | Π-needle trunk antenna certificate | RU |
| [`vortex_core.md`](vortex_core.md) | 2.8 | Reduced-order vortex-core stability laboratory | RU |
| [`master_equation.md`](master_equation.md) | — | Tornado master equation assembled from the ensemble formulas | RU |

Notes:

- Sections 2.9 (visual console) and 2.11 (analytical addendum) are documented in
  [`../../app/README.md`](../../app/README.md) and
  [`../../research/analytical_study/README.md`](../../research/analytical_study/README.md).
- Some notes are kept in Russian as archival research records; their folder
  README (`../README.md`) and `overview.md` summarize the content in English.
- Every note lists its code module, tests and committed protocol under
  `../data/`. All protocols are reproducible through `python -m lab.pipeline`
  (see [`../README.md`](../README.md)).
