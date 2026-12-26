# Tor - 🧪 LAB 🧫 — Julia clone (julia_torlab)

Полный клон лаборатории мастер-уравнения торнадо для Julia: **ноль внешних
зависимостей** (только stdlib: Printf, Random, Dates, SHA), двуязычные
докстринги/комментарии (EN + `~RU~`) и переключатель языка.

A full Julia clone of the tornado master equation lab: **zero external
dependencies** (stdlib only: Printf, Random, Dates, SHA), bilingual
docstrings/comments (EN + `~RU~`) and a language switcher.

## Что внутри / What is inside

| файл / file | назначение / purpose |
| --- | --- |
| `src/TorLab.jl` | главный модуль / the umbrella module |
| `src/lang.jl` | переключатель языка `TOR_LANG=ru\|en\|both` / language switcher |
| `src/theme.jl` | Storm-палитра, ANSI, блочный баннер TOR LAB / palette, banner |
| `src/jsonx.jl` | свой JSON-ридер/райтер / own JSON reader/writer |
| `src/physics.jl` | точный порт ядра: буквы W/K/H/T2 + SI q* / faithful core port |
| `src/timeline.jl` | шкала 1 Гц + производные диагностики (32 колонки) / 1 Hz timeline |
| `src/engines.jl` | 4 самостоятельных движка + свой radix-2 FFT / 4 standalone engines |
| `src/configs.jl` | 5 конфигов со строгой валидацией / 5 validated configs |
| `src/verify.jl` | компактная единая проверка (14 тождеств) / compact verification |
| `src/report_lite.jl` | двуязычный HTML-отчёт с SVG и RU/EN / bilingual report |
| `src/runner.jl` | полный прогон + манифест SHA-256 / full run + manifest |
| `src/cli.jl` | CLI без ArgParse / dependency-free CLI |
| `test/runtests.jl` | 64 теста / 64 tests |

## Быстрый старт / Quick start

```bash
cd julia_torlab
julia --project=. run.jl --run-all --config fast_preview   # полный прогон
julia --project=. run.jl --timeline                        # шкала 1 Гц
julia --project=. run.jl --engines --engine-seconds 120    # 4 движка
julia --project=. run.jl --verify                          # 14 тождеств
julia --project=. run.jl --lang ru|en|both                 # язык
julia --project=. test/runtests.jl                         # 64 теста
```

Результаты кладутся в `results/run_<stamp>/`: `index.html` (двуязычный
отчёт с SVG-графиками и переключателем RU/EN), `data/physics_timeline.csv`
+ `.json`, `data/engines_report.json`, `data/unified_verification.json`,
`manifest.json`, `SHA256SUMS.txt`, `logs/run.log`.

Results land in `results/run_<stamp>/` (see the list above, English names).

## Четыре движка / Four engines

1. **spectral** — псевдоспектральный вихрь НС: точная спектральная диффузия
   `exp(-nu k^2 dt)` + FFT-Пуассон (свой radix-2 FFT). Независимо
   воспроизводит закон ядра `R_c^2 = R_c0^2 + 4 nu t` (расхождение ~2%).
2. **lagrangian** — рой частиц с SPH-подобным керном poly-6.
3. **filaments** — стопка колец Био-Савара + вязкий рост `dR/dt = 2 nu/R`, RK4.
4. **buoyancy** — влажная частица Брента-Вяйсяля со скрытым теплом и
   циклострофической раскруткой, RK4.

Ни один движок не заимствует код физического ядра — у каждого своя
формулировка и своя численная схема. / No engine borrows the core's code —
each carries its own formulation and numerics.

## Границы клона / Clone scope

Порт охватывает физическое ядро (замкнутые формы), шкалу 1 Гц, движки,
конфиги, проверки, телеметрию этапов и сводный отчёт. Полный интерактивный
3D-отчёт (three.js, ~18 MB) и сцены Sculta остаются в Python-оболочке
(`tor_lab/`); Julia-клон даёт компактный двуязычный HTML со SVG-графиками.

The port covers the physics core (closed forms), the 1 Hz timeline, the
engines, the configs, the verification, the stage telemetry and the summary
report. The full interactive 3D report and the Sculta scenes remain in the
Python shell; the Julia clone ships a compact bilingual HTML with SVG charts.
