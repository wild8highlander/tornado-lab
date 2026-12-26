# Individual indicator reviews

These tables are views of the shared `indicator_library.csv`; they do not create a common physical wind target.

| Table | Categories | Records |
|---|---|---:|
| `data/curated/event_indicators.csv` | case_event_indicator, catalog_aggregate, event_qc, event_reconciliation, ncei_aggregate, ncei_reconciliation_qc, ncei_year_aggregate | 612 |
| `data/curated/environmental_indicators.csv` | derived_environmental_indicator, environmental_observation | 28 |
| `data/curated/radar_indicators.csv` | radar_metadata, radar_observation, radar_screening | 67 |
| `data/curated/model_indicators.csv` | descriptive_comparison_not_validation, model_output | 40 |

Environmental observations are context, not complete tornado-scale initial/boundary conditions. Radar moments are radial observables at finite range/pulse volume/beam height, not EF damage ratings or tangential winds. Model outputs remain descriptive-only and `physical_comparable=false`.

Missing environmental/radar fields for other events are marked in `data/curated/indicator_coverage.csv`; no values are inferred.
