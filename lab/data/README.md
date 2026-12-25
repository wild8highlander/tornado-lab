# lab/data/ — committed protocols and reference fields

The files in this folder are committed numerical protocols and reference fields
written by the single ensemble task `ensemble` in `../pipeline.py`. Protocol
file names are immutable: they are experimental records, reproducible by one
command `python -m lab.pipeline` (or for a subset by
`python -m lab.pipeline --only BLOCK`; the full block list is `--list`). All
Boussinesq/LES parameters are dimensionless and live inside the repository;
they are not observations of a specific tornado.

The unified artifact `unified_results.json` is the result of the last ensemble
run: profile, status, runtime and headline metrics of all blocks together.

`_fast/` is the smoke profile (ignored by Git, never replaces a committed
protocol). Two report companions (`stage9_pi_antenna_report.md`,
`stage11_vortex_core_report.md`) are generated on demand and also ignored.

## Core and validation

- `experiment.json` / `experiment.csv` / `experiment_baseline.csv` — block
  `gyre_experiment`: spectral branch, gyre against control.
- `stage5_validation.json` — block `validation1`: acoustic pulse, wall Couette,
  radial seed.
- `stage5_validation2.json` — block `validation2`; `acoustic_n*.json`,
  `couette_n*.json` and `stage5_validation2_radial.json` cache its per-case
  results (an interrupted sweep resumes from the cache).
- `stage4_studies.json`, `stage4_atmospheric_64_fields.npz` — block
  `atmospheric_studies`: reference fields of the atmospheric branch.
- `stage5_studies.json`, `stage5_atmospheric_48_fields.npz` — block
  `dynamics_studies`: boundaries, ghost check, 48³ run.
- `boussinesq_reference_fields.npz`, `les_fields.npz`,
  `compressible_stage3_fields.npz` — reference fields of the branches (written
  by the CLIs of `boussinesq.py` / `compressible.py`).
- `boussinesq_sensitivity.json` (+ CSVs), `les_studies.json` (+ CSVs),
  `compressible_stage3_studies.json` (+ CSVs) — blocks `boussinesq_studies`,
  `les_studies`, `compressible_studies`.

## Observation coupling

- `stage6_unified_invariants.json`, `stage6_unified_moore.json` (+ field NPZs),
  `stage6_unified_radar_pairs.json` — block `unified_moore` (R1).
- `stage6_r2_seed.json`, `stage6_r2_moore_moist_fields.npz` — block `r2_r3`
  (R2); its R3 part writes to `empirical/data/curated/`
  (`stage6_r3_comparison.json`, `comparison_manifest.json`).
- `stage6_r4_sensitivity.json` (+ cache `stage6_r4_cache/`) — block
  `r4_harness` (R4).
- `stage7_full_functions.json/.npz` — block `full_functions`: 2.1, full derived
  functions on the coupled case snapshot.
- `stage12_radial_fit.json` — block `radial_fit`: generalized profile fit from
  the Doppler snapshot, cyclostrophic Δp, condensation closure R_funnel, SPC
  EF-catalog comparison (ρ ≈ 0.494, n = 71,352).

## Lattice and needle models

- `stage8_lattice.json` — block `lattice`: 2.2, lattice matrix (directional
  check 5.7e-8).
- `stage8_needle_ensemble.json` — block `needle_ensemble`: 2.3a.
- `stage9_needles.json/.npz`, `stage9_needle_ladder.json/.npz` — block
  `needles`: 2.3b, antenna lattice and aperture ladder. The antenna matrix is
  computed when the lattice assembly fits in machine memory; otherwise the
  protocol keeps an honest reason for the skip.
- `stage9_needle_derivation.json/.npz` — block `needle_derivation`: 2.3c,
  analytic derivation of the torus constants.
- `stage9_atmospheric_needle_comparison.json` — block `needle_coupling`: 2.4.
- `stage9_preflight.json` — committed preflight record of the atmospheric
  coupling (historical; not overwritten by block 2.4).
- `stage9_pi_antenna.json` — block `pi_needles`: 2.7, Π-needles.
- `stage10_benchmark.json` — block `grid_lab`: 2.5, discretization laboratory.

## Tornado constructor and stability

- `stage11_tornado_state.json` — block `tornado_state`: 2.6, tornado
  constructor.
- `stage11_vortex_core.json`, `stage11_vortex_core_sweep.json` — block
  `vortex_core`: 2.8, core stability.
- `stage2_lattice_eigen.json` — block `lattice_eigen`: 2.10, spectrum of the
  linearized Euler equations on the lattice (including the 12³ refinement).

## Master equation

- `master_equation_assembly.json` — assembled by `python -m lab.master_equation`
  outside the ensemble task; sealed in the root `SHA256SUMS.txt`.
- `stage13_two_cylinder_corkscrew.json` — assembled by
  `python -m lab.two_cylinder`: 2.12, two-cylinder corkscrew deepening
  (unified principle, 17 closed-form identities).

Temporal stability or a small `div(u)` is not proof of spatial convergence or
physical validation of a tornado.
