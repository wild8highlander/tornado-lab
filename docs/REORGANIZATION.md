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
current `lab/solver.py` removed (the phi seed is now the only initial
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
