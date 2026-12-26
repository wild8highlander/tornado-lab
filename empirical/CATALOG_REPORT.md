# Extended overview of empirical tornadoes (SPC 1950–2025)

## Scope and coverage

The catalog includes **73,458** single tracks from SPC `actual_tornadoes.csv` for 1950–2025. The raw dump `all_tornadoes.csv` is kept separately with **74,956** rows, including state segments and continuing county codes. Segments are not counted as new tornadoes.

Sources: [SPC WCM](https://www.spc.noaa.gov/wcm/) and the [database format description](https://www.spc.noaa.gov/wcm/data/SPC_severe_database_description.pdf). The records are Damage/Storm Data records, not direct wind measurements.

## Headline indicators

- Known numeric rating: 71,912; unknown (`mag=-9`): 1,546.
- `mag >= 3`: 3,325; `mag >= 4`: 656; `mag = 5`: 60.
- Sums over catalog records: fatalities 6,341, injuries 99,311. These are sums of source records, not an independent census of people.
- Valid coordinates: 73,458; records with duration: 24,162.
- Loss values are not merged blindly: before 1996, `loss` is a categorical code; in the SPC format used from 1996 onward it is millions of dollars; in the extended full-dump schema the whole-dollar interpretation is flagged as inferred. Zero does not necessarily mean `$0`.

## Ten records with the most fatalities

| Date | Time | State | F/EF | Fatalities | Injuries | Path, km | Width, m |
|---|---|---|---|---|---|---|---|
| 2011-05-22 | 16:34:00 | MO | 5 | 158 | 1150 | 34.794 | 1463.04 |
| 1953-06-08 | 19:30:00 | MI | 5 | 116 | 844 | 30.417 | 761.695 |
| 1953-05-11 | 16:10:00 | TX | 5 | 114 | 597 | 33.635 | 533.095 |
| 1953-06-09 | 14:25:00 | MA | 4 | 94 | 1228 | 56.166 | 822.96 |
| 1955-05-25 | 22:00:00 | OK | 5 | 80 | 273 | 90.767 | 1207.008 |
| 2011-04-27 | 14:05:00 | AL | 5 | 72 | 145 | 212.433 | 2011.68 |
| 2011-04-27 | 15:43:00 | AL | 4 | 64 | 1500 | 129.842 | 2377.44 |
| 1966-03-03 | 18:30:00 | MS | 5 | 58 | 518 | 325.892 | 822.96 |
| 1971-02-21 | 16:00:00 | MS | 4 | 58 | 795 | 325.248 | 91.44 |
| 2021-12-10 | 20:54:00 | TN | 4 | 57 | 515 | 271.223 | 2377.44 |

## Ten records with the most injuries

| Date | Time | State | F/EF | Fatalities | Injuries | Path, km | Width, m |
|---|---|---|---|---|---|---|---|
| 1979-04-10 | 17:50:00 | TX | 4 | 42 | 1740 | 75.478 | 1207.008 |
| 2011-04-27 | 15:43:00 | AL | 4 | 64 | 1500 | 129.842 | 2377.44 |
| 1953-06-09 | 14:25:00 | MA | 4 | 94 | 1228 | 56.166 | 822.96 |
| 1974-04-03 | 13:30:00 | OH | 5 | 36 | 1150 | 50.372 | 487.375 |
| 2011-05-22 | 16:34:00 | MO | 5 | 158 | 1150 | 34.794 | 1463.04 |
| 1953-06-08 | 19:30:00 | MI | 5 | 116 | 844 | 30.417 | 761.695 |
| 1965-04-11 | 18:20:00 | IN | 4 | 25 | 835 | 77.249 | 804.672 |
| 1971-02-21 | 16:00:00 | MS | 4 | 58 | 795 | 325.248 | 91.44 |
| 1953-05-11 | 16:10:00 | TX | 5 | 114 | 597 | 33.635 | 533.095 |
| 1999-05-03 | 17:26:00 | OK | 5 | 36 | 583 | 59.546 | 1307.592 |

## Ten longest paths

| Date | Time | State | F/EF | Fatalities | Injuries | Path, km | Width, m |
|---|---|---|---|---|---|---|---|
| 1953-03-22 | 15:00:00 | LA | 2 | 2 | 22 | 377.713 | 182.88 |
| 1969-04-18 | 06:15:00 | GA | 2 | 0 | 30 | 350.515 | 213.055 |
| 1966-03-03 | 18:30:00 | MS | 5 | 58 | 518 | 325.892 | 822.96 |
| 1971-02-21 | 16:00:00 | MS | 4 | 58 | 795 | 325.248 | 91.44 |
| 1965-05-24 | 11:30:00 | NE | 1 | 0 | 0 | 283.888 | 9.144 |
| 1970-04-29 | 22:25:00 | OK | 2 | 0 | 2 | 274.393 | 228.6 |
| 1973-09-25 | 15:05:00 | KS | 3 | 3 | 42 | 273.106 | 91.44 |
| 2021-12-10 | 20:54:00 | TN | 4 | 57 | 515 | 271.223 | 2377.44 |
| 1975-01-12 | 10:20:00 | FL | 2 | 1 | 33 | 271.174 | 91.44 |
| 1953-05-10 | 17:30:00 | IA | 4 | 2 | 24 | 260.714 | 91.44 |

## Named context cases

The values below come from the cited full-dump SPC row. Official pages may carry revised values; they are not merged automatically.

| Case | Date | State | F/EF | Fatalities | Injuries | Path, km | Width, m | Damage*, USD |
|---|---|---|---|---|---|---|---|---|
| Bridge Creek–Moore/OKC (1999) | 1999-05-03 | OK | 5 | 36 | 583 | 59.546 | 1307.592 | 1,000,000,000 |
| Greensburg (2007; SPC full-dump row) | 2007-05-04 | KS | 5 | 11 | 63 | 41.521 | 2743.2 | 250,000,000 |
| Tuscaloosa–Birmingham (2011) | 2011-04-27 | AL | 4 | 64 | 1500 | 129.842 | 2377.44 | 2,202,500,000 |
| Joplin (2011) | 2011-05-22 | MO | 5 | 158 | 1150 | 34.794 | 1463.04 | 2,800,102,000 |
| Newcastle–Moore (2013) | 2013-05-20 | OK | 5 | 24 | 212 | 22.289 | 1737.36 | 2,000,000,000 |
| El Reno (2013) | 2013-05-31 | OK | 3 | 8 | 26 | 26.071 | 4184.294 | 300000 |

`*` Damage is a screening-only interpretation of units, not an official aggregated estimate in current dollars. Detailed alternative source records: `data/curated/case_source_comparisons.csv`.

## Indicator set

The wide table `data/curated/tornado_catalog.csv.gz` contains the original 31 fields plus derived indicators: rating and its uncertainty, fatalities/injuries/total casualties, path in miles and km, width in yards and meters, the width-to-path-length ratio, coordinates and the haversine distance, duration, season, source-clock hour, county FIPS, segment role, `om` repetition, coordinate/time/unit QC, and the `mag>=3`, `mag>=4`, `mag=5` flags. The raw segment dump is kept in `data/curated/tornado_segment_catalog.csv.gz`.

Additionally generated: summaries by year, decade, state, month, and rating; the long indicator library file (event indicators, NCEI aggregates, Moore soundings/radar, and separate model diagnostics); the data-availability matrix; the indicator dictionary; and the figure `figures/tornado_catalog_overview.png`.

## NCEI cross-check (bounded, not a complete archive)

A separate NCEI–SPC review covers nine years: 1999, 2005–2008, 2011, 2013, 2016, and 2020. `data/curated/ncei_tornado_segments.csv` contains **12,783** NCEI tornado segment rows; the location and aggregate fatality tables are stored separately. The candidate links in `ncei_spc_candidates.csv` are not a universal crosswalk and do not modify source values.

## Limitations

1. The F/EF rating is a damage-based estimate, not a direct wind measurement.
2. `ns/sn/sg` describe segments; `sg` is not a significant-tornado flag.
3. `om` is source-specific and unique only within a year; it is not a universal NCEI `EVENT_ID`.
4. Endpoint coordinates do not replace the detailed damage track.
5. Soundings/radar for other cases were not acquired; their absence is explicitly marked in `indicator_coverage.csv`.
6. Model diagnostics are not physically comparable to this catalog without a forward mapping.
7. The NCEI reconciliation is bounded to the nine cross-check years; other years are not downloaded and are not claimed as reconciled.

Reproduce: `python scripts/build_tornado_catalog.py`, `python scripts/build_ncei_reconciliation.py`, then `python scripts/build_indicator_library.py`.
