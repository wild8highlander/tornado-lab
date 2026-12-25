# empirical/tests/ — empirical regression checks

13 unittest checks over the committed corpus. Run from `empirical/`:

```bash
cd empirical
python -m unittest discover -s tests -v
```

| Test file | Covers |
|---|---|
| `test_sample.py` | Moore 2013 sample: event reconciliation, sounding rows, radar slices, acquisition/inventory integrity |
| `test_catalog.py` | Wide SPC catalog, segment dump, summaries by year/decade/state/month/rating, case overviews, NCEI reconciliation tables and indicator library counts |
| `test_comparability.py` | R3 comparability protocol: descriptive-era rows stay `comparable="false"`, every `comparable="true"` pair references the committed forward-operator protocol |

No network access is needed. Failures mean the curated files or the curation
contract changed.
