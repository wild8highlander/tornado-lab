# Обзоры отдельных эмпирических торнадо

Каждый случай ниже ссылается на конкретную строку SPC. Значения F/EF, жертв, травм, пути и ширины — source records; официальные контекстные страницы не заменяют их.

## Bridge Creek–Moore/OKC (1999)

- SPC: `data/raw/1950-2025_actual_tornadoes.csv`, строка 39851, `om=1147`.
- Дата/время source clock: 1999-05-03 17:26:00 (`tz=3`).
- Рейтинг: F 5; жертвы 36, травмы 583.
- Путь: 37.0 mi / 59.546 km; максимальная ширина: 1430.0 yd / 1307.6 m.
- Координаты: (35.13, -97.85) → (35.45, -97.43); endpoint distance 52.146 km.
- Длительность: не доступна.
- Ущерб: raw `1000.0`, интерпретация `million_usd_legacy`, screening USD `1000000000.0`.
- Контекст: https://w2.weather.gov/oun/events-19990503-may3faqs — NWS FAQ context; SPC row values retained.

## Greensburg (2007; SPC full-dump row)

- SPC: `data/raw/1950-2025_actual_tornadoes.csv`, строка 49962, `om=0705042003-01`.
- Дата/время source clock: 2007-05-04 20:03:00 (`tz=3`).
- Рейтинг: F/EF transition 5; жертвы 11, травмы 63.
- Путь: 25.8 mi / 41.521 km; максимальная ширина: 3000.0 yd / 2743.2 m.
- Координаты: (37.3934, -99.3826) → (37.6243, -99.3307); endpoint distance 26.080 km.
- Длительность: 62.0 мин..
- Ущерб: raw `250000000`, интерпретация `whole_usd_extended_schema_inferred`, screening USD `250000000.0`.
- Контекст: https://www.weather.gov/media/ict/whfiles/wh0504.txt — NWS context may use revised time/length; see case_source_comparisons.csv.

## Tuscaloosa–Birmingham (2011)

- SPC: `data/raw/1950-2025_actual_tornadoes.csv`, строка 55384, `om=1104271543-01`.
- Дата/время source clock: 2011-04-27 15:43:00 (`tz=3`).
- Рейтинг: EF 4; жертвы 64, травмы 1500.
- Путь: 80.68 mi / 129.842 km; максимальная ширина: 2600.0 yd / 2377.4 m.
- Координаты: (33.0297, -87.935) → (33.6311, -86.7436); endpoint distance 129.318 km.
- Длительность: 91.0 мин..
- Ущерб: raw `2202500000`, интерпретация `whole_usd_extended_schema_inferred`, screening USD `2202500000.0`.
- Контекст: https://www.weather.gov/bmx/event_04272011 — NWS outbreak context; casualty revisions are not silently merged.

## Joplin (2011)

- SPC: `data/raw/1950-2025_actual_tornadoes.csv`, строка 55691, `om=1105221634-01`.
- Дата/время source clock: 2011-05-22 16:34:00 (`tz=3`).
- Рейтинг: EF 5; жертвы 158, травмы 1150.
- Путь: 21.62 mi / 34.794 km; максимальная ширина: 1600.0 yd / 1463.0 m.
- Координаты: (37.0524, -94.5932) → (36.9838, -94.2213); endpoint distance 33.888 km.
- Длительность: 46.0 мин..
- Ущерб: raw `2800102000`, интерпретация `whole_usd_extended_schema_inferred`, screening USD `2800102000.0`.
- Контекст: https://www.weather.gov/media/publications/assessments/Joplin_tornado.pdf — NWS assessment context; SPC row values retained.

## Newcastle–Moore (2013)

- SPC: `data/raw/1950-2025_actual_tornadoes.csv`, строка 57702, `om=1305201356-01`.
- Дата/время source clock: 2013-05-20 13:56:00 (`tz=3`).
- Рейтинг: EF 5; жертвы 24, травмы 212.
- Путь: 13.85 mi / 22.289 km; максимальная ширина: 1900.0 yd / 1737.4 m.
- Координаты: (35.284, -97.628) → (35.341, -97.3999); endpoint distance 21.646 km.
- Длительность: 39.0 мин..
- Ущерб: raw `2000000000`, интерпретация `whole_usd_extended_schema_inferred`, screening USD `2000000000.0`.
- Контекст: https://www.weather.gov/oun/events-20130520 — Detailed Moore reconciliation is in REPORT.md.

## El Reno (2013)

- SPC: `data/raw/1950-2025_actual_tornadoes.csv`, строка 57852, `om=1305311703-01`.
- Дата/время source clock: 2013-05-31 17:03:00 (`tz=3`).
- Рейтинг: EF 3; жертвы 8, травмы 26.
- Путь: 16.2 mi / 26.071 km; максимальная ширина: 4576.0 yd / 4184.3 m.
- Координаты: (35.485, -98.096) → (35.502, -97.848); endpoint distance 22.532 km.
- Длительность: 41.0 мин..
- Ущерб: raw `300000`, интерпретация `whole_usd_extended_schema_inferred`, screening USD `300000.0`.
- Контекст: https://w2.weather.gov/oun/events-20130531-elreno — NWS FAQ context; EF3 damage rating is not a radar wind measurement.


Полный набор выбранных случаев и причин включения: `data/curated/tornado_case_overviews.csv`.
