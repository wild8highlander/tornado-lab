# Machine-learning usage guide

> **Задача — заморожена (справочный материал).** Планируемое направление R5: кривые датасеты задачи empirical, разложенные на признаковые/целевые постановки для нейросети, ведомой формулами лаборатории.
>
> Канонический дом мастер-формулы — [`../../lab/`](../../lab/README.md); индекс задач — [`../README.md`](../README.md). Активный тестовый набор — 33 теста в [`../../lab/tests/`](../../lab/tests/README.md).

This document maps every machine-learning-ready dataset in
[`empirical/`](../empirical/) (and the model-side diagnostics) onto concrete
feature/target formulations, with verified column names and loading snippets.
It is written for the planned direction of the project: **training a neural
network that, guided by the laboratory's formulas, predicts tornado motion**.

> **Framing and role in the program.** The curated corpus supports *statistical*
> learning and physics-informed experimentation, and in the roadmap
> (`ROADMAP.md`, milestone R5) trained models act as fast surrogates and
> priors for the physics solver. Keep in mind while engineering features:
> radar velocity is beam-projected radial velocity, EF ratings are
> damage-based, and the reduced solver has no calibrated physical-unit
> mapping yet (see `tasks/empirical/README.md`, "Measurement and curation
> boundaries"). Any trained model is a research instrument, not a
> forecasting tool.

## 1. Dataset inventory

### 1.1 Wide SPC tornado catalog — the tabular backbone

`tasks/empirical/data/curated/tornado_catalog.csv.gz` — **73,458 single-track rows,
1950–2025**, ~87 columns. Three column groups:

| Group | Columns (verified) | ML role |
|---|---|---|
| Raw source fields | `om, yr, mo, dy, date, time, tz, st, stf, stn, mag, inj, fat, loss, closs, slat, slon, elat, elon, len, wid, ns, sn, sg, f1..f4, fc, edat, etime` | original SPC values; use derived counterparts instead |
| Derived features | `length_km, width_m, duration_minutes, start_latitude/longitude, end_latitude/longitude, endpoint_distance_km, day_of_year, season, source_hour, source_night_flag, damage_width_to_path_length_ratio, loss_usd_log10, injuries, fatalities` | core numeric features |
| QC flags | `coordinate_valid_flag, coordinate_qc, length_valid_flag, width_valid_flag, duration_qc, mag_unknown_flag, rating_estimated_flag, loss_unit_qc, time_zone_qc, om_unique_in_source_flag` | **mandatory filters / missing-masks** |

The separate `tornado_segment_catalog.csv.gz` (74,956 rows) is the raw
multi-segment dump: use it when county-segment granularity matters, never
mixed with the single-track catalog in one training table.

### 1.2 Aggregated summaries — climatology targets

`tasks/empirical/data/curated/tornado_summary_by_year.csv` (76 rows: counts,
fatalities, valid-length/width medians, loss coverage per year), plus
`tornado_summary_by_{decade,state,month,rating}.csv`. Suitable for
climatology-level models and for stratifying train/validation splits.

### 1.3 NCEI cross-check tables

`ncei_tornado_segments.csv` (12,783 segments for the bounded years),
`ncei_tornado_locations.csv`, `ncei_tornado_fatality_summary.csv`,
`ncei_spc_candidates.csv`. Note: SPC `om` is **not** a universal NCEI
`EVENT_ID` crosswalk — join only through `event_match_key` /
`ncei_spc_candidates.csv` pairs, never implicitly.

### 1.4 Radar — the vision modality

`tasks/empirical/data/curated/ktlx_20130520_201643_low_sweeps.npz` — KTLX
(D Oklahoma City) volume `20130520_201643`, sweeps 0–1 (lowest tilts) of the
Moore tornado. Verified arrays:

```text
range_m: (380,)                        sweep{i}_azimuth_deg: (720,)
sweep{i}_elevation_deg: (720,)         sweep{i}_nyquist_velocity_m_s: (720,)
sweep{i}_reflectivity: (720, 380) float32   + _mask (bool)
sweep{i}_velocity: (720, 380) float32       + _mask (bool)
sweep{i}_spectrum_width, _differential_reflectivity,
sweep{i}_cross_correlation_ratio, _differential_phase: (720, 380) + masks
volume_start_utc, volume_end_utc (scalar strings), source_url
```

`gate_sample.csv` / `ktlx_20130520_201643_screening_candidates.csv` provide
the same gates as rows (`range_m, azimuth_deg, elevation_deg, x_km_east_of_radar,
y_km_north_of_radar, beam_height_m_approx, reflectivity_dbz, radial_velocity_m_s, ...`).

**Caveats that must survive into any model**: velocity is radial (beam
projection), Nyquist aliasing is **not** dealt with, storm motion is **not**
removed, and there is exactly one volume (~20:16 UTC). Do not train a
tangential-wind regressor on these columns without a documented forward model.

### 1.5 Soundings — environment features

`moore_soundings.csv`: 228 observed profile rows
(`pressure_hpa, height_m, temperature_c, dewpoint_c, rh_percent, mixing_ratio_g_kg,
wind_direction_deg, wind_speed_m_s, theta_k, theta_e_k, theta_v_k, height_agl_m`)
for OUN 72357 at 12 & 18 UTC. Missing winds stay blank (not zero).
`moore_sounding_indices.csv`: reported + derived bulk indices
(`most_unstable_cape_j_kg, most_unstable_cin_j_kg, precipitable_water_mm,
bulk_wind_difference_0_6km_agl_m_s, showalter_index_c, k_index_c, ...`)
with `bulk_shear_derivation` provenance.

### 1.6 Indicator tables — pre-assembled feature frames

`event_indicators.csv` (612 rows; schema
`indicator_id, event_key, case_name, category, indicator, value, units,
time_utc, source, scope, caveat, empirical_value, model_value,
physical_comparable`), and the category views `empirical_indicators.csv`,
`environmental_indicators.csv`, `radar_indicators.csv`,
`model_indicators.csv`. The `physical_comparable=false` marker on
model-comparison rows **must** be kept as an exclusion mask.

### 1.7 Model-side diagnostics

`model_baseline.json`, `model_phi_control_history.csv`,
`model_phi_gyre_history.csv`, `model_diagnostics.csv` (34 rows) — produced by
`scripts/compare_model.py` against the pre-unification spectral
prototype). Dimensionless, no physical units; use as
physics-model priors, never as observation targets.

## 2. Loading snippets

```python
import gzip
import numpy as np
import pandas as pd

# Catalog with QC filtering
with gzip.open("tasks/empirical/data/curated/tornado_catalog.csv.gz", "rt") as f:
    cat = pd.read_csv(f)

valid = cat[
    cat["coordinate_valid_flag"].astype(bool)
    & cat["length_valid_flag"].astype(bool)
    & cat["mag_unknown_flag"].eq(0)
]
features = valid[[
    "start_latitude", "start_longitude", "length_km", "width_m",
    "duration_minutes", "day_of_year", "source_hour",
]].to_numpy()
# Targets for motion prediction: endpoint coordinates or displacement vectors
targets = valid[["end_latitude", "end_longitude"]].to_numpy()

# Radar sweeps with masks -> NaN-aware arrays
z = np.load("tasks/empirical/data/curated/ktlx_20130520_201643_low_sweeps.npz",
            allow_pickle=False)
refl = np.where(z["sweep0_reflectivity_mask"], np.nan, z["sweep0_reflectivity"])
vel  = np.where(z["sweep0_velocity_mask"],     np.nan, z["sweep0_velocity"])
```

## 3. Task formulations for the planned motion-prediction NN

**Task A — environment → track geometry (tabular).**
Input: sounding/environment indicators, start coordinates, time features.
Target: displacement vector (end − start) or `length_km` + bearing.
Filter by QC flags; split train/validation **by year blocks** (e.g. train
≤2010, validate ≥2011) to limit temporal leakage; stratify error metrics by
`mag_numeric` and `state_name`.

**Task B — radar field → vortex-signature field (CNN / vision).**
Input: sweep channels as (720, 380) tensors (7 moments × 2 sweeps), masks as
extra channels; polar or cartesianised gates.
Target: next-sweep velocity field or labelled screening candidates
(`screening_candidates.csv`). One volume limits supervised scope — treat as
method development; acquisition scripts can extend to more KTLX volumes.

**Task C — physics-informed model prior (the "formulas" bridge).**
The spectral laboratory provides analytic structure to embed as priors:
Lamb–Oseen vortex profiles (validation benchmark), the φ-seed quadruplet
geometry, the Phase-Gyre rotation operator, and dimensionless diagnostics
(energy/enstrophy/`bkm_integral`). Practical route: train the NN on
simulation outputs (the pipeline task `gyre_experiment` batches over
grids/Re/modes via `--set gyre_experiment.grid=... --set gyre_experiment.steps=...`),
then
fine-tune or residual-correct against observed radial velocity — with the
sim-to-real gap documented, never silently closed.

**Task D — climatology forecasting (time series).**
Input: `tornado_summary_by_year.csv` sequences; target: next-year counts or
severity distributions. Baseline for judging whether richer models add value.

## 4. Data-quality rules (non-negotiable)

1. Keep every `*_valid_flag`, `*_qc`, `*_mask` as either a filter or an
   explicit missing-value channel — never impute blindly.
2. Do not sum raw SPC `loss` as a consistent dollar series (unit codes vary;
   see `loss_unit_qc`); use `loss_usd_log10` for screening only.
3. Time labels are source-specific (`tz`, `time_zone_qc`); for ML features use
   the derived `source_hour` / `day_of_year` rather than re-parsing strings.
4. One row per `om` in the single-track catalog — multi-segment events live
   in the segment catalog; joining requires `event_match_key`.
5. Radar: no dealiasing, no storm-motion removal was applied; document any
   preprocessing you add.

## 5. What is *not* here yet (and how to extend)

Per `tasks/empirical/README.md`, the following are deliberately absent: ERA5
reanalysis, full-day NEXRAD volumes, raw NSSL PAR/TDWR, structure-level damage
records, and a radar forward operator. `scripts/acquire_sources.py` and
`acquire_ncei_catalog.py` are the sanctioned extension points (keep the
64 MB per-file guard and manifest discipline). A future physical comparison
requires the coordinate transform, forward operator, and calibration steps
listed in `tasks/empirical/README.md` § "Remaining work before a physical comparison".

## 6. License reminder for ML use

The repository license restricts **third-party** use of the corpus as ML
training data without a written research-data agreement with the author
(`LICENSE` §3). Training your own models on this corpus as the copyright
holder is, of course, the author's own right.
