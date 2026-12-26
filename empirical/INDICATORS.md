# Empirical tornado indicator library

The file `data/curated/indicator_library.csv` contains **747** long-form indicator records:

- 50 selected SPC cases and their event indicators;
- aggregate indicators for the whole 1950–2025 catalog;
- separate NCEI segment/year aggregates for the nine cross-check years;
- detailed Moore reconciliation, soundings, and radar moments;
- separate reduced-model diagnostics and a descriptive comparison.

Categories are not mixed: `case_event_indicator`, `catalog_aggregate`, `ncei_aggregate`, `ncei_year_aggregate`, `ncei_reconciliation_qc`, `event_reconciliation`, `environmental_observation`, `radar_observation`, `radar_metadata`, `radar_screening`, `model_output`, and `descriptive_comparison_not_validation`.

`physical_comparable=false` means the numeric values must not be used as a common tornado-wind target. See `data/curated/indicator_coverage.csv` for the explicit list of missing sources and `data/curated/tornado_indicator_dictionary.csv` for wide-catalog definitions.

Main files:

- `data/curated/tornado_catalog.csv.gz` — wide catalog with 73,458 records;
- `data/curated/tornado_segment_catalog.csv.gz` — raw segment dump;
- `data/curated/tornado_case_overviews.csv` — 50 selected cases;
- `data/curated/indicator_library.csv` — long indicator library;
- `data/curated/indicator_coverage.csv` — data availability/absence;
- `data/curated/ncei_tornado_segments.csv` and `ncei_spc_candidates.csv` — separate NCEI segment/candidate reviews;
- `CATALOG_REPORT.md`, `CASE_OVERVIEWS.md`, and `NCEI_RECONCILIATION.md` — review documents.
