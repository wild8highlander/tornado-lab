# empirical/scripts/ — acquisition and curation pipeline

All scripts run from the `empirical/` folder (or with paths relative to it).
Install dependencies first: `python -m pip install -r requirements.txt`.

## Recommended order

| Order | Script | What it does |
|---:|---|---|
| 1 | `acquire_sources.py` | Downloads the small public Moore 2013 sample (SPC/NCEI rows, Wyoming soundings, one KTLX volume, NWS/SPC pages) with a 64 MB per-file guard and writes acquisition manifests. `--inventory-only` refreshes just the KTLX day listing. |
| 2 | `prepare_moore_sample.py` | Curates the downloaded sources into event CSV/JSON, sounding CSV/JSON, radar NPZ/CSV/screening candidates and the low-sweep figure. |
| 3 | `acquire_ncei_catalog.py` | Downloads bounded NCEI Storm Events files for the cross-check years (1999, 2005–2008, 2011, 2013, 2016, 2020); existing files are kept. |
| 4 | `build_ncei_reconciliation.py` | Builds NCEI segment/location/fatality tables and conservative SPC candidate pairs. |
| 5 | `build_tornado_catalog.py` | Builds the wide SPC actual/segment catalogs, summaries, 50 case overviews and the catalog figure. |
| 6 | `build_inventory.py` | Builds the source inventory and the local SHA-256 manifest after all raw files exist. |
| 7 | `compare_model.py` | Runs reduced-lab diagnostics against a solver snapshot (`TORNADO_LAB_PATH`) and writes the descriptive comparison. |
| 8 | `build_indicator_library.py` | Builds the long indicator library and separate category review tables. |
| 9 | `package_catalog.py` | Packages the empirical project into a verified ZIP (`--full` for the complete archive). |

```bash
cd empirical
python -m pip install -r requirements.txt
python scripts/acquire_sources.py
python scripts/prepare_moore_sample.py
python scripts/acquire_ncei_catalog.py
python scripts/build_ncei_reconciliation.py
python scripts/build_tornado_catalog.py
python scripts/build_inventory.py
python scripts/compare_model.py
python scripts/build_indicator_library.py
python -m unittest discover -s tests -v
```

`acquire_sources.py` has a 64 MB per-file guard and does not download the full
KTLX day. Network access is needed only for the acquisition scripts; curation
and tests work on the committed files.

Optional dependencies: `arm-pyart` is used to decode the KTLX Level II volume
when available; `pypdf` is optional for reading downloaded NWS PDFs.
