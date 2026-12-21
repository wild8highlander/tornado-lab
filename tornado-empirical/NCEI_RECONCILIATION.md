# NCEI–SPC reconciliation (bounded cross-check)

NCEI tornado segments are kept separate from SPC whole-track rows. Candidate links are diagnostic only; no source values are merged.

Total NCEI tornado segment rows: **12783** across 9 years.

| Year | NCEI segments | SPC actual rows | Unique strong candidates | Ambiguous strong | Provisional | No candidate |
|---|---:|---:|---:|---:|---:|---:|
| 1999 | 1520 | 1339 | 924 | 17 | 513 | 66 |
| 2005 | 1343 | 1263 | 684 | 17 | 439 | 203 |
| 2006 | 1263 | 1103 | 612 | 23 | 447 | 181 |
| 2007 | 1242 | 1132 | 724 | 8 | 448 | 62 |
| 2008 | 1954 | 1704 | 1094 | 9 | 729 | 122 |
| 2011 | 2074 | 1704 | 968 | 19 | 864 | 223 |
| 2013 | 1053 | 916 | 552 | 11 | 425 | 65 |
| 2016 | 1081 | 976 | 631 | 12 | 372 | 66 |
| 2020 | 1253 | 1090 | 472 | 5 | 647 | 129 |

## Limitations

1. NCEI EVENT_ID rows can be county/zone segments of one tornado; do not sum them as independent tornadoes without a segment grouping rule.
2. SPC actual rows are whole tracks; candidate links are not a universal EVENT_ID/om crosswalk.
3. Candidate matching uses same year/date/state, rating compatibility, source-clock and endpoint-distance thresholds; strong candidates additionally require length/casualty compatibility. It does not prove event identity.
4. NCEI damage suffixes K/M/B are interpreted only for screening; no inflation adjustment or SPC loss merging is performed.
5. Fatality output is aggregate only; individual fatality records are not needed for this catalog.
6. Years outside the nine cross-check years are not represented in the NCEI tables and are explicitly not claimed as reconciled.

Files: `data/curated/ncei_tornado_segments.csv`, `ncei_tornado_locations.csv`, `ncei_tornado_fatality_summary.csv`, and `ncei_spc_candidates.csv`.
