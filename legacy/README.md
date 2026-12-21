# Legacy materials

This directory preserves historical artifacts that are **not** part of the
current development line but are kept byte-for-byte for scientific
reproducibility and provenance. Nothing here is required to run the current
components (`../lab/`, `../research/`, `../empirical/`).

## `lab-snapshot/` — pre-Stage-3 laboratory snapshot

A byte-for-byte copy of the laboratory as it existed before the Stage 3
(compressible), Stage 4 (SI finite-volume) and Stage 5 (atmospheric dynamics)
extensions. It contains the older `solver.py` that still exposes the
`initial_condition` (`phi | taylor_green | abc`) and `normalize_energy`
configuration keys, plus:

- `validation.py` — the analytical validation suite (planar Taylor–Green
  embedded in 3D, genuine 3D ABC/Beltrami, Lamb–Oseen radial benchmark);
- `VALIDATION_REPORT.md` — the saved-run validation report;
- `data/validation/` — the committed validation outputs.

**Why it is kept:** the committed empirical model diagnostics
(`../empirical/data/curated/model_*.csv`, `descriptive_comparison.csv`) were
produced by `empirical/scripts/compare_model.py` **against this snapshot**.
The current `../lab/` solver removed the two configuration keys above, so it is
not drop-in compatible with that script. Keeping the snapshot makes the
committed diagnostics exactly reproducible:

```bash
cd ../empirical
python scripts/compare_model.py   # LAB defaults to ../legacy/lab-snapshot
```

The snapshot can also run its own validation suite unchanged:

```bash
cd lab-snapshot
python validation.py --grid 16 --re 20 --dt 0.02 --steps 25
```

**Status:** superseded by `../lab/`; do not develop here. Its README is kept
as `README.md` inside the snapshot for context.

## `nsb/` — navier-stokes-b bundle downloader

`download_nsb_bundle.py` and `nsb_tree.json` are a small helper that downloads
a selected subset (monograph extracts, reports, lab scripts, figures) of the
[`wild8highlander/navier-stokes-b`](https://github.com/wild8highlander/navier-stokes-b)
repository via the GitHub raw endpoint. The φ-attractor seed and the
Phase-Gyre operator implemented in `../lab/` originate from that project.

```bash
cd nsb
python download_nsb_bundle.py   # writes download_report.json into nsb-bundle-work/
```

Paths are relative to the script location; no absolute workspace paths are
used. The script is a provenance helper, not a part of the laboratory.
