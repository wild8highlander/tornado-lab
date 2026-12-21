# Статус и развитие физической модели

## Обновление статуса: Stage 6 — унификация выполнена

Этот документ писался до объединения компонентов, когда наблюдательных
данных в архиве не было. Сейчас они лежат в `../empirical/` и **подключены
к решателю** (вехи R1 и наблюдательная половина R2/R3 из
`../docs/ROADMAP.md`):

- **Зондирование OUN 72357** (12 и 18 UTC) — конфигурация `sounding_csv` /
  `sounding_utc` в `atmospheric_fv.py` заменяет изотермический фон на
  наблюдённый профиль; покоящееся состояние остаётся точным дискретным
  равновесием (норма RHS 1.6e-20, тест `test_sounding_background_is_exact_discrete_equilibrium`).
- **Кориолис** — `rotation=True` добавляет `-f (z×ρu)` в импульс без вклада
  в энергию; f задаётся напрямую в SI (`coriolis_f_s1`) или через Ro.
- **Разделённая теплопроводность** — `kappa = (mu_mol/Pr + mu_t/Pr_t)·cp`,
  то же замыкание, что в `compressible.py`.
- **Единая диагностика** — энстрофия, полный тензор вихревого растяжения,
  молекулярная и SGS-диссипация теперь считаются одинаково во всех четырёх
  ветках (см. таблицу инвариантов в `unified/STAGE6_UNIFIED_REPORT.md`).
- **Радар и трек SPC** — `unified/radar_reference.py` извлекает
  привязанный к треку куплет скорости из объёма KTLX; пер-парный протокол
  сопоставимости в `lab/data/stage6_unified_radar_pairs.json` — все пары
  остаются `comparable=false` с явными обоснованиями.
- **HTTP API** — `app.py` принимает выбор ветки
  `ns | boussinesq | compressible | atmospheric_fv`.

Списки ниже описывают текущее состояние кода и продолжают действовать;
численные результаты унификации — в `unified/STAGE6_UNIFIED_REPORT.md`.

## Реализовано в исходном архиве
- Псевдоспектральный несжимаемый Navier–Stokes на периодическом безразмерном боксе.
- FFT-производные, ротор, Leray-проекция, 2/3-деалиасинг, Heun RK2.
- Reduced 3D phi-seed и геометрический Phase-Gyre оператор.

## Добавлено в этом расширении
- Связанная несжимаемая Boussinesq-система для скорости и безразмерной плавучести.
- Параметр фоновой стратификации N² и скалярная диффузия через Pr.
- Синтетические начальные радиальный приток и восходящий поток.
- Диагностическое восстановление нулевого среднего давления из уравнения Пуассона.
- Диагностика завихренности, вихревого растяжения, вязкой и скалярной диссипации.
- Опциональное постоянное по Cs Smagorinsky LES-замыкание для импульса и плавучести; SGS-диссипация диагностируется отдельно.
- Экспорт трёхмерных полей NPZ и исследования чувствительности к сетке/шагу.

## Не реализовано и не должно подразумеваться
- Переменная плотность, сжимаемость, уравнение состояния и полная энергия атмосферы.
- Физические единицы SI и реальные атмосферные граничные условия.
- Температура в K: b — безразмерная переменная плавучести, N² — безразмерный параметр.
- Наблюдаемые профили ветра конкретного торнадо и эмпирическая калибровка
  (данные уже в `../empirical/`; подключение — вехи R1–R2 в `../docs/ROADMAP.md`).
- Эмпирически откалиброванная LES/RANS-модель атмосферной турбулентности.
- Пространственно сходящаяся DNS реального торнадо или прогноз реального события.
- Подключение Boussinesq-поля к существующей браузерной визуализации.

## Интерпретация сохранённых проверок
- 15 unit-тестов проверяют конечность, интерфейсы, экспорт, div(u)≈0 и знак SGS-энергетического вклада.
- Временное исследование на сетке 16³ показывает малые различия для выбранного
  короткого интервала и выбранных метрик.
- Пространственное исследование показывает заметный рост enstrophy и max-vorticity
  с увеличением сетки. Это признак неразрешённых малых масштабов/чувствительности,
  а не основание заявлять о сходимости.
- Все параметры Boussinesq-прогона — синтетические параметры архива/модели, не
  экспериментальные наблюдения торнадо.

## LES-проверка
- `run_les_studies.py` воспроизводит сравнение LES on/off и чувствительность к сетке/шагу.
- В тестовом прогоне `grid=16`, `Re=400`, `dt=0.0005`, `t=0.02`, `Cs=0.16`:
  SGS кинетическая диссипация в финале положительна (около 0.02369 в безразмерных единицах).
- Мгновенная мощность SGS-силы в начальном поле отрицательна (около -0.02388), то есть модель отводит энергию из разрешённого поля.
- Это проверка знака и реализации выбранного замыкания, а не доказательство, что коэффициент Cs или сама модель подходят конкретному торнадо.
- Пространственная чувствительность остаётся существенной; пространственная сходимость не заявляется.

## Stage 3 addition: compressible variable-density branch

`compressible.py` is a separate conservative, dimensionless, periodic
compressible ideal-gas solver. It evolves density, momentum and total energy;
pressure and temperature are recovered from a calorically-perfect ideal-gas
closure. It reuses the Phi-Gyre-derived initial velocity from the archive.
Molecular viscosity and heat conduction are included; optional Smagorinsky SGS
stress and heat flux provide an LES branch.

This addition is not an SI atmospheric simulation. The periodic initial density
modulation is an idealized unstable convection test, not a measured atmospheric
sounding or hydrostatic background. Radial inflow/updraft remain initial
conditions rather than open-boundary forcing. The domain has no ground or open
storm-environment boundaries. No observational calibration is possible from
the current archive. The resolution study is not converged: enstrophy and peak
vorticity rise materially over N=8,16,24,32.
