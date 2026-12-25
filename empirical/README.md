# Moore 2013 empirical sample + wide SPC/NCEI catalog

> **Задача — заморожена (справочный материал).** Эмпирический корпус: Moore 2013 (SPC/NCEI, два зондирования OUN, объём KTLX NEXRAD) + каталог SPC 1950–2025 (73 458 треков) с ограниченной сверкой NCEI; воспроизводимые скрипты загрузки.
>
> Канонический дом мастер-формулы — [`../../lab/`](../../lab/README.md); индекс задач — [`../README.md`](../README.md). Активный тестовый набор — 33 теста в [`../../lab/tests/`](../../lab/tests/README.md).

This workspace curates a deliberately small, source-linked sample for the
Newcastle–Moore tornado of **20 May 2013**. It is the observational anchor
of Tornado Lab: the curated event (SPC/NCEI records, two observed OUN
soundings, one KTLX Level II volume) feeds the model–data coupling
specified in [`../docs/ROADMAP.md`](../docs/ROADMAP.md) — sounding-driven
initialization, radar-anchored seeding and a per-pair comparability
protocol. Until that coupling is implemented, model diagnostics from the
preserved spectral snapshot are descriptive and every pairing keeps the
`comparable=false` flag, which R3 turns into an audited per-pair protocol.

## Folder layout

| Folder / file | Role |
|---|---|
| [`data/`](data/README.md) | Raw sources (`data/raw/`), curated tables (`data/curated/`) and manifests; see [`data/README.md`](data/README.md) |
| [`scripts/`](scripts/README.md) | Acquisition, curation, reconciliation, catalogue and packaging pipeline; see [`scripts/README.md`](scripts/README.md) |
| [`tests/`](tests/README.md) | Regression checks of the committed corpus (13 tests); see [`tests/README.md`](tests/README.md) |
| [`figures/`](figures/README.md) | Diagnostic figures |
| `REPORT.md`, `CATALOG_REPORT.md`, `NCEI_RECONCILIATION.md`, `INDICATORS.md`, `INDICATOR_REVIEWS.md`, `CASE_OVERVIEWS.md` | Research reports and tables |
| `ARCHIVE_MANIFEST.json` | ZIP scope, file list, sizes, per-file SHA-256 values |

## What is included

- One SPC whole-track record (`om=451537`) and two NCEI county segments
  (`EVENT_ID=451537` in McClain County and `451572` in Cleveland County).
- Two observed University of Wyoming profiles for Norman station `72357` at
  12 and 18 UTC on 2013-05-20.
- One KTLX NEXRAD Level II volume, `20130520_201643`, with curated sweeps `0`
  and `1`, a gate sample, screening candidates, and a diagnostic figure.
- A reproducible source inventory/checksum manifest and an acquisition script.
- Descriptive model diagnostics of the dimensionless spectral prototype
  (produced by the pre-unification solver; see `REPORT.md`). They serve as
  the model-side reference until the coupling supplies physically matched
  quantities (see `../docs/ROADMAP.md`, R2–R3).

## Wide catalog phase

The original Moore sample is preserved and expanded with:

- SPC `actual_tornadoes.csv`: **73,458** source-declared single-track rows for 1950–2025, plus a separate **74,956**-row raw segment dump.
- Fifty selected case overviews, source-version comparisons, year/decade/state/month/rating summaries, QC fields, and a catalog figure.
- A bounded NCEI cross-check for **1999, 2005–2008, 2011, 2013, 2016 and 2020**: **12,783** tornado segment rows, linked locations, aggregate fatality summaries, and conservative SPC candidate pairs. This is not a complete 1950–2025 NCEI reconciliation.
- Separate event, environmental, radar, and model indicator tables/reviews, with missing-data markers and `physical_comparable=false` for reduced-model comparisons.
- A source/raw-file manifest covering the original Moore sources and the added SPC/NCEI files. Raw SPC `loss` values are not summed as a consistent dollar series.

See `CATALOG_REPORT.md`, `CASE_OVERVIEWS.md`, `NCEI_RECONCILIATION.md`, `INDICATORS.md`, and `INDICATOR_REVIEWS.md`.

## Measurement and curation boundaries

These items describe how to read the data correctly; they are fact sheets,
not disclaimers.

1. **EF ratings are damage-based ratings.** They are not direct radar radial
   velocities, tangential winds, or universal 10-m/3-s wind measurements.
2. **Radar velocity is radial.** It is measured along the beam at finite range,
   pulse volume, and beam height. This sample does not dealias, remove storm
   motion, or convert radial velocity to tangential/10-m/3-s wind.
3. **Soundings and reanalysis are environmental context.** A point sounding is
   not a complete tornado-scale three-dimensional initial/boundary condition.
   ERA5, full-day NEXRAD, raw NSSL PAR/TDWR data, and structure-level damage
   records are not downloaded in this phase.
4. **SPC `om` is not a universal NCEI `EVENT_ID` crosswalk.** The whole-track
   SPC row and county-segment NCEI rows have different scopes.
5. **Time labels are source-specific.** The database conversion uses the stated
   fixed UTC−6 offset and shows America/Chicago CDT separately. The NWS page
   mixes CST-labelled tables with CDT narrative; see the report and QC JSON.
6. **No empirical/model error metric is claimed yet.** `comparison_manifest.json`
   marks every physical pairing `comparable=false` because the reduced solver
   has no calibrated geographic or physical-unit mapping. The coupling program
   (`../docs/ROADMAP.md`, milestone R3) defines the forward operator and
   common-grid protocol under which individual pairs flip to
   `comparable=true` with a written rationale.

## Reproduce

Python 3.10+ is recommended. Install the core dependencies:

```bash
cd empirical
python -m pip install -r requirements.txt
```

Run the acquisition and curation pipeline:

```bash
# Existing files are retained. --force re-downloads the small sample.
python scripts/acquire_sources.py

# Curate event CSV/JSON, sounding CSV/JSON, radar NPZ/CSV, and figure.
python scripts/prepare_moore_sample.py

# Acquire only the bounded NCEI cross-check years (existing files are retained).
python scripts/acquire_ncei_catalog.py

# Build NCEI segment/location/fatality tables and conservative SPC candidates.
python scripts/build_ncei_reconciliation.py

# Build the wide SPC actual/segment catalogs, summaries, case reviews, and figure.
python scripts/build_tornado_catalog.py

# Build the source inventory and local SHA-256 manifest after all raw files exist.
python scripts/build_inventory.py

# Run reduced-lab diagnostics and write the descriptive comparison.
python scripts/compare_model.py

# Build the long indicator library and separate category views.
python scripts/build_indicator_library.py

# Regression checks for the Moore sample, wide catalog, NCEI review, and indicators.
python -m unittest discover -s tests -v
```

The acquisition script has a 64 MB per-file guard and does **not** download the
full KTLX day. The saved listing contains 323 objects totaling 2,445,066,817
compressed bytes (about 2.28 GiB); only the listing was downloaded. To refresh
just that listing:

```bash
python scripts/acquire_sources.py --inventory-only
```

The optional SPC tabular `OUN.txt` lead returned HTTP 404. The SPC GIF and the
Wyoming text profiles are retained, but the GIF is not treated as tabular
sounding data. PDF text extraction is optional (`pypdf`); the curated numerical
outputs do not depend on it.

## Main outputs

| Path | Purpose |
|---|---|
| `REPORT.md` | Event, sounding, radar, QC, and model-boundary report |
| `data/curated/moore_event_reconciliation.json` | Scope, sums, coordinates, time conversion, and QC flags |
| `data/curated/moore_spc_whole_track.csv` | SPC whole-track source row with derived units |
| `data/curated/moore_ncei_segments.csv` | Two NCEI county segments, explicitly not separate tornadoes |
| `data/curated/moore_ncei_locations.csv` | Event location points/endpoints |
| `data/curated/moore_soundings.csv` | 228 observed profile rows; missing winds remain blank |
| `data/curated/moore_sounding_indices.csv` | Reported indices and clearly labelled derived bulk shear |
| `data/curated/ktlx_20130520_201643_summary.json` | Radar metadata, selected-range statistics, and limitations |
| `data/curated/ktlx_20130520_201643_low_sweeps.npz` | Full selected-range arrays for sweeps 0 and 1 |
| `data/curated/ktlx_20130520_201643_gate_sample.csv` | Deterministic decimated gate sample |
| `data/curated/ktlx_20130520_201643_screening_candidates.csv` | Bounded, explicitly labelled screening candidates |
| `figures/ktlx_20130520_201643_low_sweeps.png` | Reflectivity/radial-velocity diagnostic figure |
| `data/curated/empirical_inventory.csv` | Source links, coverage, variables, status, sizes, and hashes |
| `data/source_manifest.json` | Full source manifest, raw-file hashes, and NEXRAD day inventory |
| `data/raw_file_manifest.csv` | Every raw-directory file, including derivatives and acquisition metadata |
| `ARCHIVE_MANIFEST.json` | ZIP scope, file list, sizes, and per-file SHA-256 values |
| `data/raw/acquisition_manifest.json` | Acquisition status, hashes, and optional-source failures |
| `data/curated/empirical_indicators.csv` | Empirical indicators separated from model outputs |
| `data/curated/model_baseline.json` | Reduced-lab control/gyre diagnostics and histories |
| `data/curated/model_diagnostics.csv` | Model-only diagnostics; no physical units assigned |
| `data/curated/descriptive_comparison.csv` | Side-by-side diagnostics; comparability pending the coupling protocol (ROADMAP R3) |
| `data/curated/comparison_manifest.json` | Validation status and requirements for a future physical metric |
| `data/curated/physical_mapping_template.json` | Blank template; not a mapping or calibration |
| `data/curated/tornado_catalog.csv.gz` | Wide SPC actual-track catalog with derived indicators and QC |
| `data/curated/tornado_segment_catalog.csv.gz` | Separate raw SPC segment dump |
| `data/curated/tornado_case_overviews.csv` | Fifty selected case reviews and source links |
| `data/curated/case_source_comparisons.csv` | Source-version differences; no silent merging |
| `data/curated/ncei_tornado_segments.csv` | Bounded NCEI tornado segment table |
| `data/curated/ncei_spc_candidates.csv` | Conservative candidate pairs, not a universal crosswalk |
| `data/curated/indicator_library.csv` | Long event/environmental/radar/model indicator library |
| `data/curated/{event,environmental,radar,model}_indicators.csv` | Separate category review tables |
| `data/curated/indicator_coverage.csv` | Available, not acquired, and not-physically-comparable markers |

## Archive

Rebuild the deliverable with:

```bash
python scripts/package_catalog.py
```

This writes `empirical.zip` beside the project. By default it
creates a compact, viewer-sized archive and omits only these two bulky added
NCEI details downloads from the ZIP (they remain in the workspace):

- `data/raw/StormEvents_details-ftp_v1.0_d2008_c20260323.csv.gz`
- `data/raw/StormEvents_details-ftp_v1.0_d2011_c20260323.csv.gz`

Their curated derivatives, source URLs, and SHA-256 values remain in the archive;
`ARCHIVE_MANIFEST.json` lists the omissions explicitly. After extracting the
compact ZIP, reacquire them before a full NCEI rebuild if needed:

```bash
python scripts/acquire_ncei_catalog.py --years 2008,2011 --kinds details
```

The archive contains only `tornado-empirical/` files, excludes caches/bytecode/
partial downloads, and includes per-file SHA-256 values. The packaging script
verifies ZIP CRCs and refuses other project roots. Use `python
scripts/package_catalog.py --full` for the complete archive, which may exceed
the viewer's size limit.

Raw source files are under `data/raw/`. Curated derivatives are under
`data/curated/`; do not overwrite raw files when changing the curation logic.

## Relationship to the numerical lab

`scripts/compare_model.py` runs against a solver snapshot supplied through
the `TORNADO_LAB_PATH` environment variable. The committed descriptive
diagnostics were produced against the pre-unification, periodic, dimensionless
reduced spectral prototype. Its analytical Taylor–Green/ABC/Lamb–Oseen
checks validate numerical schemes, not the Moore tornado or the φ/gyre
hypothesis. The current `lab/` solver has evolved further (Boussinesq,
compressible, atmospheric finite-volume branches); see `../lab/README.md`.
The existing lab HTTP server was smoke-checked at `/api/health` and `/api/state`
(HTTP 200); no empirical API endpoint or full-scale solver run was added here.

## Remaining work before a physical comparison

A future validation requires, at minimum:

- a documented coordinate transform and storm-motion/translation model;
- a radar forward operator with range, pulse volume, beam height, radial
  projection, Nyquist/aliasing treatment, and quality control;
- a separately labelled damage-forward model if EF ratings are to be compared
  with simulated winds;
- a sounding/reanalysis-to-initial/boundary-condition procedure with
  uncertainties; and
- a physically scaled, full-scale convective/tornado solver with convergence
  studies.

Until those exist, the appropriate output is descriptive curation and numerical
diagnostics—not a tornado-wind inversion or empirical validation claim.
