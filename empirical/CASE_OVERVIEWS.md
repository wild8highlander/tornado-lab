# Individual empirical tornado case overviews

Each case below cites a specific SPC row. The F/EF rating, fatalities, injuries, path, and width values are source records; official context pages do not replace them.

## Bridge Creek–Moore/OKC (1999)

- SPC: `data/raw/1950-2025_actual_tornadoes.csv`, row 39851, `om=1147`.
- Date/time (source clock): 1999-05-03 17:26:00 (`tz=3`).
- Rating: F 5; fatalities 36, injuries 583.
- Path: 37.0 mi / 59.546 km; maximum width: 1430.0 yd / 1307.6 m.
- Coordinates: (35.13, -97.85) → (35.45, -97.43); endpoint distance 52.146 km.
- Duration: not available.
- Damage: raw `1000.0`, interpretation `million_usd_legacy`, screening USD `1000000000.0`.
- Context: https://w2.weather.gov/oun/events-19990503-may3faqs — NWS FAQ context; SPC row values retained.

## Greensburg (2007; SPC full-dump row)

- SPC: `data/raw/1950-2025_actual_tornadoes.csv`, row 49962, `om=0705042003-01`.
- Date/time (source clock): 2007-05-04 20:03:00 (`tz=3`).
- Rating: F/EF transition 5; fatalities 11, injuries 63.
- Path: 25.8 mi / 41.521 km; maximum width: 3000.0 yd / 2743.2 m.
- Coordinates: (37.3934, -99.3826) → (37.6243, -99.3307); endpoint distance 26.080 km.
- Duration: 62.0 min.
- Damage: raw `250000000`, interpretation `whole_usd_extended_schema_inferred`, screening USD `250000000.0`.
- Context: https://www.weather.gov/media/ict/whfiles/wh0504.txt — NWS context may use revised time/length; see case_source_comparisons.csv.

## Tuscaloosa–Birmingham (2011)

- SPC: `data/raw/1950-2025_actual_tornadoes.csv`, row 55384, `om=1104271543-01`.
- Date/time (source clock): 2011-04-27 15:43:00 (`tz=3`).
- Rating: EF 4; fatalities 64, injuries 1500.
- Path: 80.68 mi / 129.842 km; maximum width: 2600.0 yd / 2377.4 m.
- Coordinates: (33.0297, -87.935) → (33.6311, -86.7436); endpoint distance 129.318 km.
- Duration: 91.0 min.
- Damage: raw `2202500000`, interpretation `whole_usd_extended_schema_inferred`, screening USD `2202500000.0`.
- Context: https://www.weather.gov/bmx/event_04272011 — NWS outbreak context; casualty revisions are not silently merged.

## Joplin (2011)

- SPC: `data/raw/1950-2025_actual_tornadoes.csv`, row 55691, `om=1105221634-01`.
- Date/time (source clock): 2011-05-22 16:34:00 (`tz=3`).
- Rating: EF 5; fatalities 158, injuries 1150.
- Path: 21.62 mi / 34.794 km; maximum width: 1600.0 yd / 1463.0 m.
- Coordinates: (37.0524, -94.5932) → (36.9838, -94.2213); endpoint distance 33.888 km.
- Duration: 46.0 min.
- Damage: raw `2800102000`, interpretation `whole_usd_extended_schema_inferred`, screening USD `2800102000.0`.
- Context: https://www.weather.gov/media/publications/assessments/Joplin_tornado.pdf — NWS assessment context; SPC row values retained.

## Newcastle–Moore (2013)

- SPC: `data/raw/1950-2025_actual_tornadoes.csv`, row 57702, `om=1305201356-01`.
- Date/time (source clock): 2013-05-20 13:56:00 (`tz=3`).
- Rating: EF 5; fatalities 24, injuries 212.
- Path: 13.85 mi / 22.289 km; maximum width: 1900.0 yd / 1737.4 m.
- Coordinates: (35.284, -97.628) → (35.341, -97.3999); endpoint distance 21.646 km.
- Duration: 39.0 min.
- Damage: raw `2000000000`, interpretation `whole_usd_extended_schema_inferred`, screening USD `2000000000.0`.
- Context: https://www.weather.gov/oun/events-20130520 — Detailed Moore reconciliation is in REPORT.md.

## El Reno (2013)

- SPC: `data/raw/1950-2025_actual_tornadoes.csv`, row 57852, `om=1305311703-01`.
- Date/time (source clock): 2013-05-31 17:03:00 (`tz=3`).
- Rating: EF 3; fatalities 8, injuries 26.
- Path: 16.2 mi / 26.071 km; maximum width: 4576.0 yd / 4184.3 m.
- Coordinates: (35.485, -98.096) → (35.502, -97.848); endpoint distance 22.532 km.
- Duration: 41.0 min.
- Damage: raw `300000`, interpretation `whole_usd_extended_schema_inferred`, screening USD `300000.0`.
- Context: https://w2.weather.gov/oun/events-20130531-elreno — NWS FAQ context; EF3 damage rating is not a radar wind measurement.


The full set of selected cases and inclusion reasons: `data/curated/tornado_case_overviews.csv`.
