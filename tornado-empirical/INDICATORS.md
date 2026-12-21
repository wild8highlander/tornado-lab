# Библиотека показателей эмпирических торнадо

Файл `data/curated/indicator_library.csv` содержит **747** длинных записей показателей:

- 50 выбранных SPC-случаев и их событных индикаторов;
- сводные показатели всего каталога 1950–2025;
- отдельные NCEI segment/year aggregates для девяти cross-check лет;
- подробное Moore reconciliation, soundings и radar moments;
- отдельные reduced-model diagnostics и descriptive comparison.

Категории не смешаны: `case_event_indicator`, `catalog_aggregate`, `ncei_aggregate`, `ncei_year_aggregate`, `ncei_reconciliation_qc`, `event_reconciliation`, `environmental_observation`, `radar_observation`, `radar_metadata`, `radar_screening`, `model_output` и `descriptive_comparison_not_validation`.

`physical_comparable=false` означает, что числовые значения нельзя использовать как общий tornado-wind target. См. `data/curated/indicator_coverage.csv` для явного списка отсутствующих sources и `data/curated/tornado_indicator_dictionary.csv` для определений wide catalog.

Главные файлы:

- `data/curated/tornado_catalog.csv.gz` — широкий каталог 73 458 записей;
- `data/curated/tornado_segment_catalog.csv.gz` — raw сегментный дамп;
- `data/curated/tornado_case_overviews.csv` — 50 выбранных случаев;
- `data/curated/indicator_library.csv` — длинная библиотека показателей;
- `data/curated/indicator_coverage.csv` — доступность/отсутствие данных;
- `data/curated/ncei_tornado_segments.csv` и `ncei_spc_candidates.csv` — отдельные NCEI segment/candidate reviews;
- `CATALOG_REPORT.md`, `CASE_OVERVIEWS.md` и `NCEI_RECONCILIATION.md` — обзоры.
