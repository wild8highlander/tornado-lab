# Repository reorganization (2026-12-21)

This note documents the reorganization of the repository from three nested
snapshot directories into the current layout. No scientific content was
deleted; every unique historical artifact is preserved under `legacy/` and
`research/archive/`.

## Before → after

```text
BEFORE (260 files, nested duplicate snapshots)      AFTER
────────────────────────────────────────────────    ─────────────────────
phi-tornado-lab/tornado-lab/            ───────►    lab/
phi-tornado-lab/research/               ───────►    research/
tornado-empirical/                      ───────►    empirical/
tornado-lab/tornado-lab/  (old snapshot) ──────►    legacy/lab-snapshot/
tornado-lab/download_nsb_bundle.py      ───────►    legacy/nsb/
tornado-lab/nsb_tree.json               ───────►    legacy/nsb/
tornado-lab/phi-gyre-research-bundle/   ───────►    research/archive/
  └─ RESEARCH_REPORT.md, README.archive.md,
     archive_report.json, research/* (old copy)
tornado-lab/nws_moore.html              ─ deleted   byte-identical duplicate of
tornado-lab/spc_wcm.html                              empirical/data/raw/*
tornado-lab/tornado-empirical/          ─ deleted   100% older copy of
                                                      tornado-empirical/ (0
                                                      unique files; verified)
tornado-lab/phi-gyre-research-bundle/   ─ unpacked  contents preserved in
  └─ phi-gyre-research-bundle.zip                     research/archive/
```

## What was verified before deletion

1. `tornado-lab/nws_moore.html` and `tornado-lab/spc_wcm.html` — SHA-256
   identical to `empirical/data/raw/nws_moore.html` / `spc_wcm.html`.
2. `tornado-lab/tornado-empirical/` — an earlier Moore-only phase of the
   empirical workspace. File-by-file comparison against the wide-catalog
   version found **zero unique files**; the five differing files
   (`ARCHIVE_MANIFEST.json`, `README.md`, `empirical_inventory.csv`,
   `package_catalog.py`, `test_sample.py`) are all superseded by the newer
   wide-catalog revisions.
3. The complete intentionally-removed list is exactly four files: the two
   byte-identical HTML duplicates above, plus the old
   `phi-tornado-lab/tornado-lab/.gitignore` (replaced by the root
   `.gitignore`) and the `phi-gyre-research-bundle.zip` archive itself —
   unpacked, not deleted.

The bundle ZIP was **unpacked instead of kept as an archive**: its `research/`
copy (older `phi_model.py`, `run_audit.py`, results, `RESEARCH_REPORT.md`) is
preserved 1:1 in `research/archive/bundle/`, its build script, download log and
archive report live in `research/archive/`, and its archived laboratory
snapshot is preserved 1:1 in `legacy/lab-snapshot/`.

## Why `legacy/lab-snapshot/` must exist

The committed empirical model diagnostics
(`empirical/data/curated/model_baseline.json`, `model_phi_control_history.csv`,
`model_phi_gyre_history.csv`, `model_diagnostics.csv`,
`descriptive_comparison.csv`) were produced by `empirical/scripts/compare_model.py`
against the **pre-Stage-3** solver. That solver still exposes the
`initial_condition` and `normalize_energy` configuration keys, which the
current `lab/core/solver.py` removed (the phi seed is now the only initial
condition, and initial fields are no longer energy-normalized). Pointing the
script at the current solver would change the committed numbers.

Therefore the old snapshot is kept byte-for-byte and
`compare_model.py` defaults to it:

```python
LAB = os.environ.get("TORNADO_LAB_PATH", ROOT.parent / "legacy" / "lab-snapshot")
```

Override `TORNADO_LAB_PATH` to compare against any other solver snapshot; any
such rerun must be committed as new descriptive diagnostics, not as a
replacement of the historical ones.

## Other fixes applied

- Stale absolute paths (`/home/user/...`) replaced with repository-relative
  paths in `empirical/README.md`, `empirical/REPORT.md`,
  `empirical/scripts/package_catalog.py`, `legacy/nsb/download_nsb_bundle.py`.
- `empirical/scripts/package_catalog.py` zip naming updated
  (`tornado-empirical.zip` → `empirical.zip`, arcname `empirical/…`).
- `lab/README.md`: quick-start path (`cd lab`), current structure tree, and
  honest notes that sensitivity/validation JSON protocols are produced by the
  `run_*` scripts and are not committed.
- Root documentation added: `README.md`, `LICENSE`, `CITATION.cff`,
  `CONTRIBUTING.md`, `.gitignore`, CI workflow (`.github/workflows/ci.yml`),
  issue/PR templates, `docs/MACHINE_LEARNING.md`.
- Added archival notices atop `research/archive/RESEARCH_REPORT.md` and
  `README.archive.md` marking them as historical snapshots (their numbers
  match `research/archive/bundle/results/`, not `research/results/`).

## Raw data policy

Raw sources (`empirical/data/raw/`, ~194 MB, including the 42 MB KTLX radar
volume and NCEI/SPC archives) remain committed: the corpus is intended to stay
self-contained and, ultimately, usable for machine-learning research
(`docs/MACHINE_LEARNING.md`). The acquisition scripts can rebuild everything
from the recorded URLs and SHA-256 manifests if a fresh checkout is ever
needed.

## Two-stage reorganization (2026-12-22)

The laboratory was consolidated into a **two-stage system**:

- **Stage 1 — verified core** (`lab/STAGE1_CORE.md`): the former internal
  milestones 1–6 merged into one core with subsystem directories:
  - `lab/core/` ← `lab/solver.py`, `lab/boussinesq.py`, `lab/compressible.py`,
    `lab/atmospheric_fv.py`, `lab/run_boussinesq_studies.py`,
    `lab/run_les_studies.py`, `lab/run_compressible_studies.py`,
    `lab/run_stage4_studies.py`, `lab/STAGE3_REPORT.md`,
    `lab/STAGE4_REPORT.md`;
  - `lab/validation/` ← `lab/run_stage5_studies.py`,
    `lab/run_stage5_validation.py`, `lab/run_stage5_validation2.py`,
    `lab/STAGE5_REPORT.md`, `lab/STAGE5_VALIDATION_REPORT.md`,
    `lab/STAGE5_VALIDATION2_REPORT.md`;
  - `lab/unified/` += `lab/run_stage6_studies.py`, `lab/STAGE6_REPORT.md`.
- **Stage 2 — extensions** (`lab/stage2/STAGE2_REPORT.md`): the overlay
  working stages 7–10 applied and unified into one package `lab/stage2/`:
  - modules: `operators.py`, `full_functions.py`, `lattice.py`,
    `needle_model.py`, `needles.py`, `needle_derivation.py`,
    `needle_coupling.py`, `vortex_grid_lab.py`
    (formerly `lab/unified/<same>.py`);
  - run scripts: `run_full_functions.py` (← `run_stage7_full_functions.py`),
    `run_lattice.py` (← `run_stage8_lattice.py`), `run_needles.py`
    (← `run_stage9_needles.py`), `run_needle_derivation.py`
    (← `run_stage9_derivation.py`), `run_needle_ensemble.py`
    (← `run_stage8_needles.py`), `run_needle_coupling.py`
    (← `run_stage9_atmospheric_comparison.py`);
  - tests: `lab/stage2/tests/` (72) — `test_operators.py`,
    `test_full_functions.py`, `test_lattice.py`, `test_needles.py`,
    `test_needle_derivation.py`, `test_needle_model.py`
    (← `test_stage8_needles.py`), `test_needle_coupling.py`
    (← `test_stage9_needle_coupling.py`), `test_vortex_grid_lab.py`;
  - docs: `lab/stage2/docs/STAGE2_*.md` ← `lab/STAGE7_NUMERICS.md`,
    `lab/STAGE8_LATTICE.md`, `lab/STAGE9_NEEDLES.md`,
    `docs/STAGE8_NEEDLE_MODEL_RU.md`, `docs/STAGE9_ATMOSPHERIC_COUPLING_RU.md`,
    `docs/STAGE10_GRID_LAB_RU.md`;
  - data: `lab/stage2/data/` ← the Stage-2 protocol files of `lab/data/`
    (`stage7_full_functions.*`, `stage8_lattice.json`,
    `stage8_needle_ensemble.json`, `stage9_needles.*`,
    `stage9_needle_ladder.*`, `stage9_needle_derivation.*`,
    `stage9_preflight.json`, `stage10_benchmark.json`); protocol file names
    are kept unchanged because they are immutable experimental records.

Other changes in the same reorganization: imports are package-style
(`core.*`, `unified.*`, `stage2.*` with `lab/` on `PYTHONPATH`); the CI lab
job runs `pytest tests stage2/tests`; `lab/requirements.txt` gains
`scipy>=1.10` (Stage-2 sparse algebra); committed `__pycache__` artifacts
were removed and a real `.gitignore` added. No committed protocol content
changed — all numerical records are byte-identical to the versions produced
by their committed scripts.
