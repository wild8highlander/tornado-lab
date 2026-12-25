# tasks/lab_stages/ — legacy numerical ensemble (frozen)

The historical numerical heart of the project, kept as reference material.
Everything in this folder was superseded by the master equation in
[`../../lab/`](../../lab/README.md): the ensemble's committed protocols are
now the **anchor protocols** the master equation verifies its letters against
(six of them live byte-identically in [`../../lab/data/`](../../lab/data/README.md),
the rest stays here in [`data/`](data/)).

## What is inside

- **Solver branches** — `solver.py` (pseudo-spectral NS, φ-seed, Phase-Gyre
  Bθ control), `boussinesq.py` (+ Smagorinsky LES), `compressible.py`
  (conservative ideal gas), `atmospheric_fv.py` (SI finite volume,
  well-balanced hydrostatics).
- **Observation coupling** — `sounding.py`, `moisture.py`, `moving_frame.py`,
  `radar_reference.py`, `forward_operator.py`, `radial_fit.py` (curated
  Moore 2013 records in `../empirical/data/curated/`).
- **Extension layer 2.1–2.11** — `operators.py`, `full_functions.py` (2.1),
  `lattice.py` (2.2), `needle_model.py`/`needles.py`/`needle_derivation.py`
  (2.3), `needle_coupling.py` (2.4), `vortex_grid_lab.py` (2.5),
  `tornado_state.py` (2.6), `pi_needles.py` (2.7),
  `vortex_core_stability.py` (2.8), `lattice_eigen.py` (2.10).
- **Synthesis** — `master_equation.py` and `two_cylinder.py` are NOT here
  anymore: their canonical home is `../../lab/`. The copies that previously
  lived in the research packages remain frozen as historical records.
- `pipeline.py` — the single `ensemble` task (26 blocks in physics order,
  ending with the corkscrew and the master assembly).
- `app.py` + `static/` — zero-dependency HTTP console over the four branches.
- `data/` — committed protocols of the ensemble blocks (validation campaigns,
  unified Moore coupling, needle and lattice certificates, benchmark), the
  reference NPZ fields they were computed from, and the combined run summary
  `unified_results.json` (written by a full run).
- `docs/` — per-block methodology (`overview.md`, `numerics.md`, …) plus the
  verification report `VERIFICATION.md` and the model-scope note
  `MODEL_SCOPE.md` (moved from the repository `docs/`).

## Running

Requires Python 3.10+ with numpy and scipy.

```bash
cd tasks/lab_stages
PYTHONPATH=. python -m pipeline --list                       # 26 blocks
PYTHONPATH=. python -m pipeline --only gyre_experiment       # one block
PYTHONPATH=. python -m pipeline --fast                       # smoke profile -> data/_fast/
PYTHONPATH=. python app.py --host 0.0.0.0 --port 8000        # HTTP console
```

The task resolves the empirical corpus through its own directory
(`../empirical/data/curated/…`), which stays valid under `tasks/`.

## Status and caveats

- **Frozen** (reference material). No new development happens
  here; the pytest suite was removed per the restructuring decision.
- The committed protocols remain immutable experimental records; a full
  `python -m pipeline` reproduces them byte-identically (the synthesis blocks
  write through the same standalone CLI serializers).
- The prototype was never a validated tornado laboratory, a proof of
  Navier–Stokes regularity or a tornado forecast — see `docs/MODEL_SCOPE.md`
  for the exact boundaries.
