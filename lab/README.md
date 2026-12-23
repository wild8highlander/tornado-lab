# PHI·GYRE — исследовательская лаборатория (прототип)

> **Двухстадийная структура (2026-12-22).** Лаборатория организована как
> единая система из двух стадий. **Stage 1 — верифицированное ядро**:
> `core/` (ветки решателей), `validation/` (контролируемые эксперименты),
> `unified/` (сопряжение с наблюдениями); обзор —
> [`STAGE1_CORE.md`](STAGE1_CORE.md). **Stage 2 — расширения**:
> `stage2/` (численные операторы, решёточная матрица, игольные модели,
> атмосферная связь, grid lab); единый отчёт —
> [`stage2/STAGE2_REPORT.md`](stage2/STAGE2_REPORT.md). Разделы ниже с
> названиями «Stage 3…6» — исторические внутренние вехи Stage 1; разделы
> «Stage 7…9» теперь являются блоками Stage 2 (пронумерованы 2.1–2.5 в
> отчёте Stage 2, исходная нумерация сохранена для происхождения).

Интерактивная лаборатория соединяет две идеи из репозитория
[`wild8highlander/navier-stokes-b`](https://github.com/wild8highlander/navier-stokes-b):

1. **φ-аттрактор** — reduced 3D-seed, вдохновлённый `PHI_MONOGRAPH_RU/EN`:
   симметричный квадруплет **13, 13, 21, 21** и отношение **R₁/R₂ = φ =
   (1 + √5)/2**. Это не двумерная траектория точечных вихрей монографии и не
   точное воспроизведение её конфигурации.
2. **Phase-Gyre / Bθ** — поточечный поворот Родрига скорости вокруг локальной оси
   завихренности. Формула и протоколы находятся в
   [`phase-gyre-atlas`](https://github.com/wild8highlander/navier-stokes-b/tree/main/phase-gyre-atlas).

Начальное четырёхвихревое поле задаёт φ-seed, а фазовая гиря включается как
управление: **контроль**, **постоянная гиря** или **импульсная гиря**. Расчёт
выполняется на Python-ядре, а браузер получает состояние поля, трассеры и метрики
через HTTP API одного источника.

> **Важно о происхождении модели и статусе.** Монография содержит уравнения
> двумерной точечно-вихревой модели; эта лаборатория их не решает и не валидирует.
> Здесь используется отдельная явная reduced 3D-параметризация
> `r=(R_branch-a)+a*t², z=z0+h*t`, `t=-1,+1`. Она является моделирующим выбором,
> а не восстановлением недостающего кода. Прототип не является завершённой или
> валидированной лабораторией торнадо, доказательством регулярности Навье–Стокса
> или прогнозом реального торнадо. Независимые проверки точечно-вихровой части
> находятся в `../research/` архива.

## Быстрый запуск

Требуется Python 3.10+ и NumPy. Веб-интерфейс не использует CDN, React или другие
внешние UI-зависимости.

```bash
cd lab
python -m pip install -r requirements.txt
python app.py --host 0.0.0.0 --port 8000
```

Откройте `http://localhost:8000` или live preview, который показывает Arena.
В браузере:

- выберите **Фазовая гиря Bθ**, **Контроль** или **Импульс**;
- задайте `Re`, угол `θ`, силу `gain`, сетку `16³/24³/32³` и затравку;
- нажмите **Применить и перезапустить**;
- запустите расчёт, поставьте на паузу, сделайте один шаг или экспортируйте CSV;
- вращайте поле мышью и масштабируйте колесом.

## Что именно считается

### Уравнения

На периодическом боксе `[0, 2π]³` решается несжимаемая система Навье–Стокса:

```text
∂u/∂t + (u·∇)u = -∇p + νΔu + Coriolis,
div u = 0,       ν = 1/Re.
```

Для проекции используется роторная форма:

```text
P[(u·∇)u] = P[u × ω],       ω = curl u.
```

Численная схема:

- псевдоспектральное представление по FFT;
- сетки `8³`, `16³`, `24³`, `32³`;
- 2/3-деалиасинг;
- проекция Лера после нелинейных операций;
- интегрирование Хёна (RK2) с шагом `dt` по умолчанию `0.025`;
- необязательный член Кориолиса `f = 1/Ro`.

### Фазовая гиря

Для локальной оси `n = ω/|ω|` и поперечной компоненты `u⊥` используется:

```text
Bθ[u] = u + sin(θ_eff) (n × u⊥) - (1 - cos(θ_eff)) u⊥.
```

Угол регуляризуется, чтобы избежать особенности в узлах `ω = 0`:

```text
n = ω / sqrt(|ω|² + δ²)
θ_eff = θ · gain · gate · |ω| / sqrt(|ω|² + δ²)
```

После поворота обязателен повторный Leray projection: поточечный поворот общего
векторного поля сам по себе не гарантирует дискретную несжимаемость. Лаборатория
отдельно записывает изменение энергии на кике, изменение при проекции и их сумму,
поэтому цена управления видна, а не скрыта.

Импульсный режим использует то же окно, что и атлас Phase-Gyre:
`t ∈ [0.75, 2.15]`.

### Метрики

| Метрика | Описание |
|---|---|
| `energy` | `E = 0.5 ⟨|u|²⟩` |
| `enstrophy` | `0.5 ⟨|ω|²⟩` |
| `vorticity_max` | `‖ω‖∞` |
| `bkm_integral` | трапецеидальный `∫ ‖ω‖∞ dt` |
| `dissipation` | `ν ⟨|ω|²⟩` |
| `divergence_max` | контроль проекции Лера |
| `gyre_cumulative_energy_delta` | суммарное изменение энергии от гиревых киков |

Трассеры — только визуализационный слой: они переносятся по тому же полю скорости
с периодической трилинейной интерполяцией. Четыре метки Γ на 3D-вью — якоря
исходной геометрии, а не утверждённые траектории частиц DNS.

## CLI-эксперименты

Один прогон с сохранением JSON и CSV:

```bash
python run_experiment.py --grid 16 --re 400 --steps 200 --mode gyre --output data/gyre.json
```

Сравнение с контролем:

```bash
python run_experiment.py --grid 16 --steps 200 --mode gyre --compare --output data/comparison.json
```

Будут созданы `comparison.json`, `comparison.csv` и `comparison_baseline.csv`.


## Дополнение: Boussinesq-модель (безразмерная)

Файл `boussinesq.py` добавляет отдельный связанный решатель скорости и скалярной
плавучести, повторно используя `SpectralGrid` и `initial_phi_field` из `solver.py`.
Он решает периодическую несжимаемую Boussinesq-систему:

```text
du/dt = P[u × ω + b e_z] + Re^-1 Δu
db/dt = -u·∇b - N² w + (Re·Pr)^-1 Δb
div(u) = 0
```

`b` и `N²` здесь безразмерные модельные параметры. Это позволяет исследовать
связь вихревого поля с плавучестью и устойчивой/неустойчивой стратификацией,
но не превращает исходный периодический бокс в атмосферную модель с SI-единицами.

Запуск: `python boussinesq.py --grid 16 --steps 100 --dt 0.005`.

**Строгие ограничения:** Boussinesq-приближение использует постоянную опорную
плотность и не является уравнениями Навье—Стокса с переменной плотностью.
Профили наблюдаемого ветра, температура и плотность конкретного торнадо в
исходном архиве отсутствуют; поэтому эмпирическая калибровка не выполняется.
Добавлено опциональное постоянное-Cs Smagorinsky LES-замыкание для переноса
импульса и плавучести. Оно использует подсеточную вихревую вязкость и
турбулентное число Прандтля; SGS-диссипация выводится отдельно. Это не динамическая
LES, не RANS и не эмпирически откалиброванная модель атмосферной турбулентности.
Пространственные и временные сравнения остаются исследованиями чувствительности,
а не доказательством сходимости DNS.

Запуск с LES:

```bash
python boussinesq.py --grid 16 --steps 40 --dt 0.0005 --les \
  --smagorinsky-cs 0.16 --turbulent-prandtl 0.7 \
  --output data/les_run.json --field-output data/les_fields.npz
```

Воспроизведение LES on/off и исследований сетки/шага:

```bash
python run_les_studies.py
```

## HTTP API

`/api/reset` принимает выбор физической ветки:

```json
{ "branch": "atmospheric_fv", "config": { "grid": 24, "rotation": true,
  "coriolis_f_s1": 8.43e-5, "sounding_csv": "empirical/data/curated/moore_soundings.csv",
  "sounding_utc": "2013-05-20T12:00:00Z" } }
```

Ветки: `ns` (спектральный NS + фазовая гиря), `boussinesq`, `compressible`,
`atmospheric_fv` (SI; опции зондирования, Кориолиса и LES). Остальные маршруты
следуют выбранной ветке.

| Метод | Путь | Назначение |
|---|---|---|
| GET | `/api/health` | проверка работоспособности |
| GET | `/api/state` | конфигурация, метрики, история, поле и трассеры |
| POST | `/api/reset` | сброс с JSON-конфигурацией |
| POST | `/api/step` | `{ "steps": 1 }` — сделать шаги |
| POST | `/api/run` | сброс + пакетный прогон |
| GET | `/api/export.csv` | история метрик |
| GET | `/api/export.json` | сохранённая история и конфигурация |

Пример:

```bash
curl -X POST http://localhost:8000/api/step \
  -H 'Content-Type: application/json' -d '{"steps": 10}'
```

## Тесты

```bash
PYTHONPATH=. python -m pytest tests stage2/tests -q   # Stage 1 (91) + Stage 2 (72)
```

Тесты проверяют золотое отношение, дивергентность начального поля и проекции,
конечность RK2-шага, измерение гиревого кика и CSV-экспорт, а также все
блоки Stage 2 (операторы, полные функции, решётку, иглы, вывод, связь,
grid lab).

## Ограничения

Это компактный исследовательский прототип, а не проверенный DNS торнадо:

- φ-seed — reduced 3D-параметризация, а не решение уравнений монографии;
  короткие прогоны и диагностика дивергенции не являются DNS-валидацией торнадо;
- периодический бокс вместо реальной атмосферы;
- нет рельефа, стратификации, плавучести, облаков и граничных слоёв;
- разрешение небольшое, поэтому тонкая структура вихря не разрешена;
- фазовая гиря — отдельный геометрический управляющий оператор, а не вывод из
  уравнений Навье–Стокса;
- проекция после поворота может менять энергию; это явно измеряется;
- результаты нельзя истолковывать как доказательство глобальной регулярности или
  как прогноз реального торнадо.

## Структура

```text
lab/
├── app.py                     # unified HTTP server: 4 physics branches via /api/reset
├── run_experiment.py          # CLI и control/gyre comparison
├── STAGE1_CORE.md             # обзор Stage 1 (верифицированное ядро)
├── core/                      # Stage 1: ветки решателей
│   ├── solver.py              # NumPy pseudo-spectral core, phi seed, Bθ, diagnostics
│   ├── boussinesq.py          # dimensionless coupled velocity/buoyancy extension
│   ├── compressible.py        # веха 3: conservative compressible ideal-gas branch
│   ├── atmospheric_fv.py      # вехи 4-6: SI finite-volume prototype with sounding/Coriolis
│   ├── run_boussinesq_studies.py / run_les_studies.py
│   ├── run_compressible_studies.py / run_stage4_studies.py
│   └── STAGE3_REPORT.md / STAGE4_REPORT.md
├── validation/                # Stage 1: контролируемые эксперименты (веха 5)
│   ├── run_stage5_studies.py / run_stage5_validation.py / run_stage5_validation2.py
│   └── STAGE5_REPORT.md / STAGE5_VALIDATION_REPORT.md / STAGE5_VALIDATION2_REPORT.md
├── unified/                   # Stage 1: сопряжение с наблюдениями (веха 6)
│   ├── sounding.py / moving_frame.py / moisture.py / radar_reference.py / forward_operator.py
│   ├── run_stage6_studies.py / run_unified_moore.py / run_stage6_r2_r3.py
│   └── STAGE6_REPORT.md / STAGE6_UNIFIED_REPORT.md
├── stage2/                    # Stage 2: расширения (единый пакет)
│   ├── STAGE2_REPORT.md       # единый отчёт 2.1–2.6
│   ├── operators.py / full_functions.py / run_full_functions.py   # 2.1
│   ├── lattice.py / run_lattice.py                                # 2.2
│   ├── needle_model.py / needles.py / needle_derivation.py        # 2.3
│   ├── run_needle_ensemble.py / run_needles.py / run_needle_derivation.py
│   ├── needle_coupling.py / run_needle_coupling.py                # 2.4
│   ├── vortex_grid_lab.py                                         # 2.5
│   ├── tornado_state.py / run_tornado_state.py                    # 2.6
│   ├── docs/                  # методология каждого блока
│   ├── data/                  # закоммиченные протоколы Stage 2
│   └── tests/                 # 72 теста Stage 2
├── MODEL_SCOPE.md             # scope and development status of the physical model
├── static/                    # index.html, styles.css, app.js (no CDN)
├── tests/                     # 91 тест Stage 1 (решатели/валидация/сопряжение)
├── data/                      # закоммиченные протоколы и эталонные поля Stage 1
└── requirements.txt
```

### Повторяемые численные проверки расширения

```bash
python -m unittest discover -s tests -v
PYTHONPATH=. python -m pytest tests stage2/tests -q   # полный набор (163 теста)
PYTHONPATH=. python core/run_boussinesq_studies.py
PYTHONPATH=. python core/boussinesq.py --grid 16 --steps 40 --dt 0.001 \
  --output data/my_run.json --field-output data/my_fields.npz
PYTHONPATH=. python unified/run_unified_moore.py --grid 32 --steps 500 \
  --spectral-steps 60 --atmospheric-steps 60    # Stage-6 протоколы в lab/data/
```

`boussinesq.py` экспортирует полный массив `u,v,w`, компоненты завихренности,
плавучесть и давление в NPZ. Координаты и поля безразмерные; массивы можно
загрузить через `numpy.load` для отдельной 3D-визуализации. Существующий браузерный
интерфейс пока визуализирует прежний `TornadoSimulation`, а не этот новый модуль.

В `data/` сохранены эталонные поля расширений (NPZ). Полные JSON-протоколы
чувствительности воспроизводятся скриптами и в репозиторий не коммитятся:

```bash
PYTHONPATH=. python core/run_boussinesq_studies.py   # writes data/boussinesq_sensitivity.json
```

Два воспроизводимых исследования при конечном времени `t=0.02` охватывают
сетки 8³, 16³, 24³, 32³ и шаги 0.002, 0.001, 0.0005. Временная
чувствительность на сетке 16³ мала для перечисленных метрик,
но пространственная чувствительность завихренности остаётся заметной. Поэтому
эти результаты НЕ подтверждают пространственную сходимость.

## Stage 3: conservative variable-density compressible extension

The new `compressible.py` module adds a separate, conservative, dimensionless
compressible ideal-gas branch. It does not replace the original incompressible
spectral solver or the Boussinesq/LES modules.

Conserved variables are `rho`, `rho*u_x`, `rho*u_y`, `rho*u_z`, and `rho*E`.
The module advances mass, momentum, and total energy with pseudo-spectral
periodic flux divergences, a calorically-perfect ideal-gas closure, Newtonian
viscous stress, Fourier heat conduction, and an optional Smagorinsky SGS
stress/heat-flux closure. It reuses the archive's `initial_phi_field` through
the existing Boussinesq initializer, including the parameterized radial-inflow
and updraft perturbation.

Run a short compressible experiment from this directory:

```bash
PYTHONPATH=. python compressible.py --grid 16 --dt 1e-5 --steps 10
```

Run reproducible DNS/LES, time-step, and resolution comparisons:

```bash
PYTHONPATH=. python run_compressible_studies.py
```

Outputs are written under `data/` as JSON and CSV. The DNS/LES pair is built
from exactly identical initial conservative states; only the SGS switch differs.

### Stage-3 scope and limitations

* This is a **dimensionless periodic-box compressible ideal-gas model**, not an
  atmospheric model in SI units and not an open-boundary storm simulation.
* Density and temperature are evolved through conservative mass/total-energy
  equations and the ideal-gas equation of state. The initial density profile is
  a smooth periodic, deliberately unstable perturbation for a convection test;
  it is not a measured sounding or a hydrostatic atmosphere.
* The gravity term is applied to density departures from the domain mean, i.e.
  in a uniformly accelerating reference frame. A periodic box cannot represent
  a globally hydrostatic atmosphere under constant gravity without further
  modelling choices.
* The Phi-Gyre field, radial inflow, and updraft are initial-condition choices.
  They do not constitute sustained boundary inflow. The periodic domain has no
  ground, open lateral boundary, storm environment, or tornado translation.
* “DNS” here means the no-SGS resolved compressible branch. The present grids
  do not establish that all dynamically relevant scales are resolved. LES uses
  a constant-coefficient Smagorinsky closure and is not observationally tuned.
* The archive contains no observed tornado wind/thermodynamic profiles. No
  empirical calibration or real-event reconstruction is claimed.
* The short resolution study shows that enstrophy and peak vorticity continue
  to change materially as the grid is refined. Spatial convergence is **not
  demonstrated**. The time-step comparison is a short-horizon sensitivity
  check, not a formal convergence proof.

---

## Stage 4: SI atmospheric finite-volume prototype

A separate non-periodic finite-volume branch is available in
`atmospheric_fv.py`. It maps the existing archive Phi-Gyre/Boussinesq velocity
seed into a 6000 m × 6000 m × 3000 m Cartesian domain, uses an explicitly
assumed isothermal hydrostatic ideal-gas reference atmosphere, and evolves
conservative compressible variables in SI units. It includes Rusanov inviscid
fluxes, molecular viscosity, heat conduction, gravity with a discrete
hydrostatic balance correction, and an optional Smagorinsky SGS term.

This is not empirically calibrated: the archive contains no observed tornado
wind or thermodynamic profiles. The boundary conditions are fixed ambient
reservoir approximations; the lower wall's viscous treatment is approximate.
See `STAGE4_REPORT.md` for assumptions, numerical checks, results, and
limitations.

Run:

```bash
PYTHONPATH=. pytest -q
PYTHONPATH=. python run_stage4_studies.py
```


## Stage 5 controlled validation experiments

See `STAGE5_VALIDATION_REPORT.md` for the acoustic pulse boundary comparison,
analytic wall-shear reconstruction check, and zero-initial-radial-velocity
experiment (JSON protocol is produced by `run_stage5_validation.py` and is not
committed). The acoustic comparison did not demonstrate a lower reflection
ratio for the current characteristic boundary.

## Stage 5 Validation 2

Validation 2 adds a multi-resolution, multi-amplitude, two-probe acoustic
reflection comparison; a moving-upper-wall unsteady Couette benchmark with
analytical Stokes-solution comparison; and three radial-flow controls
(vortex-only, pressure-only, and combined). The characteristic boundary did
not reduce the measured reflection ratio in this test. The moving-wall Couette
benchmark showed decreasing profile and wall-shear errors from Nz=16 to Nz=32.
The vortex-only control produced weak outward radial motion, while the cases
with a central pressure deficit produced inward motion. These are idealized
numerical checks, not empirical tornado validation.

Run the new study with:

```bash
PYTHONPATH=. python run_stage5_validation2.py
```

See `STAGE5_VALIDATION2_REPORT.md` for
methods, results, and limitations (JSON protocol is produced by
`run_stage5_validation2.py` and is not committed). The validation test suite
currently has 43 passing tests.

---

## Stage 6: наблюдаемая влага, шторм-относительный фрейм и forward-оператор

Вехи R2–R4 (`docs/ROADMAP.md`) реализованы поверх неизменного сухого ядра;
отчёт — `STAGE6_REPORT.md`, протоколы коммитятся скриптами.

**Правило области действия.** Используются только формулы, уже есть в
репозитории на коммите `96790cf` (`p = ρRT`, гидростатика, поток Русанова,
вязкие/Fourier-замыкания `atmospheric_fv.py`, плавучесть `boussinesq.py`,
геометрия луча `prepare_moore_sample.py`), плюс тождества над столбцами,
закоммиченными в `empirical/data/curated/moore_soundings.csv`. Формулы
насыщения, скрытой теплоты и микрофизики в репозитории нет — поэтому фазовые
переходы не считаются, а не импортируются извне.

**Влажная SI-ветка** (`unified/moisture.py`, класс
`MoistAtmosphericFiniteVolume`):

- пар `r_v(z)` — дословно закоммиченный столбец `mixing_ratio_g_kg`,
  переносится как консервативный трассер `ρ r_v` теми же upwind-потоками,
  что и импульс;
- диагностическое насыщение — тождество данных `r_vs = r_v / RH` по
  закоммиченному столбцу `rh_percent`;
- влажный фон — `T_v = T · θ_v / θ` по закоммиченным `theta_k` и `theta_v_k`,
  плотность `ρ = p / (R_d T_v)` по идеальному газу репозитория; well-balanced
  поправка пересчитана на эту плотность, поэтому покой — точное дискретное
  равновесие (RHS < 1e-12, тест).

```json
{ "branch": "atmospheric_fv", "config": { "grid": 24, "moisture": true,
  "ambient_wind": true,
  "frame_velocity_east_ms": 9.108, "frame_velocity_north_ms": 2.789,
  "frame_bearing_deg": 72.974, "seed_cyclonic": true,
  "sounding_csv": "empirical/data/curated/moore_soundings.csv",
  "sounding_utc": "2013-05-20T12:00:00Z" } }
```

**Шторм-относительный фрейм** (`unified/moving_frame.py`): длительность и
скорость торнадо из тайминга SPC/NCEI (39 мин → 9.525 м/с), азимут трека
72.974°, документированная привязка SPC↔KTLX (1243 с), ветер среды минус
фрейм на входных границах, φ-seed повёрнут в систему трека и ограничен
радарной оценкой скорости (25 м/с, сложенный пик куплета).

**Forward-оператор и флипы** (`unified/forward_operator.py`,
`unified/run_stage6_r2_r3.py`): геометрия луча 4/3-R⊕ (та же формула, что в
`prepare_moore_sample.py`), радиальная проекция, фолдинг Найриста по
закоммиченным per-ray пределам, общая полярная сетка (720×380) и одинаковый
оператор сдвига для обеих сторон; P1/P2/P5 получают `comparable=true` в
`empirical/data/curated/stage6_r3_comparison.json` (куплет 0.4754 против
0.4331 с⁻¹; пик 26.091 против 26.0 м/с; дрейф якоря 355 м < 1000 м), P3/P4
остаются false с обоснованием. CI-ассерция —
`empirical/tests/test_stage6_comparability.py`.

**R4-конвейер** (`run_stage6_studies.py`): лестница сеток (по умолчанию
24→32; `--full` — 48→64→96, часы счёта), dt с фиксированным горизонтом,
ансамбль ±10 % по `velocity_scale_ms`, контроль Кориолиса, таблица
разрешающих разностей (сырые относительные различия метрик репозитория, без
индекса сходимости) с явной оговоркой «не доказательство сходимости»:

```bash
python run_stage6_studies.py --ladder 24,32 --steps 12   # быстрая лестница
python run_stage6_studies.py --full                      # полная по ROADMAP
```

**UI**: ветка `atmospheric_fv` полностью управляема из браузера — пресет
Moore-2013 (кнопка «Пресет Moore-2013» собирает конфигурацию R1+R2 из
коммитов), SI-метрики (макс. скорость м/с, влага у земли г/кг, столбовая вода
кг/м², относительная влажность %), выбор слайса ωz / |u| / w / q_v.

## Stage 2 (блок 2.1): матричный операторный слой и «полные функции»

Отчёт — [`stage2/docs/STAGE2_NUMERICS.md`](stage2/docs/STAGE2_NUMERICS.md). Мотивация: после Stage 6 физика опередила
численную инфраструктуру — производные величины считались ручными
`np.gradient`-срезами, эллиптические задачи не решались. Закрыто двумя
модулями, собранными из собственных разностных коэффициентов репозитория:
каждая запись матрицы — это коэффициент `np.gradient` или `1/h`-разность
граней из `atmospheric_fv.rhs`, а не импортированный численный метод.

**Операторы** (`stage2/operators.py`): разреженные CSR-матрицы градиента до
граней и дивергенции (точное сопряжение `div = −Gᵀ`, консервативная форма
`Gᵀ f` с нулевыми суммами столбцов), лапласиан `∇² = div∘grad` Кронекер-сборкой
(сдвинутая косинус-мода — точный дискретный собственный вектор, 1.2e-19),
прямое пуассоновское решение (LU с калибровкой константы), ячеечный градиент
с совпадением с `np.gradient(edge_order=2)` до 5.5e-17, ротор
(`curl(grad) = 0` точно), функция тока (реконструкция бездивергентна до
1e-15).

**Полные функции** (`stage2/full_functions.py`): компоненты завихренности и
полный бюджет ωz (адвекция + растяжение + наклон + диффузия), возмущение
давления `p′ = p_model − p_bg(z)` (минимум коллокализован с максимумом ωz —
тест), спиральность и шторм-относительная спиральность 0–3 км по
наблюдённому ветру с committed движением шторма, сообщённые индексы
MUCAPE/MUCIN/LCL/PW из закоммиченного
`moore_sounding_indices.csv` и диагностика `dθe/dz` по столбцу `theta_e_k`
(отрицательный минимум — потенциально неустойчивый слой), столбовая вода.

**Уже посчитано** на закоммиченном снимке Stage-6 (без новых прогонов
солвера — `stage2/run_full_functions.py`, результаты в
`stage2/data/stage7_full_functions.npz/.json`): p′ −4856/+4067 Па, столбовая вода
21.60 кг/м² (сходится со Stage-6), SRH 288.8/123.5 м²/с² (12/18 UTC),
сообщённые MUCAPE 4434.8/3316.2 Дж/кг и MUCIN −42.0/0.0 Дж/кг, минимум
`dθe/dz` −103.6 К/км на 1484 м.

```bash
python stage2/run_full_functions.py          # пересчитать всё (секунды)
PYTHONPATH=. python -m pytest stage2/tests/test_operators.py -q          # тесты операторов
PYTHONPATH=. python -m pytest stage2/tests/test_full_functions.py -q     # тесты функций
```

## Stage 2 (блок 2.2): решёточная матрица собственной схемы

Отчёт — [`stage2/docs/STAGE2_LATTICE.md`](stage2/docs/STAGE2_LATTICE.md). Матрица `A(q)` = `d rhs/d state` на
собственной решётке репозитория (cell-centred, поток Русанова со сдвигом,
well-balanced гравитация, Кориолис, upwind-трассер), собранная по кирпичикам
из производных тех же отношений, что и в `atmospheric_fv.rhs`. Точная часть
(топология, покомпонентный якобиан, масса/импульс, кососимметрия Кориолиса)
проверена directional-проверкой и тестами; энергетическая строка —
экспериментальная (остаток направленной производной ~39% от нормы строки,
гипотеза — субградиент max скорости Русанова). Артефакт:
`stage2/data/stage8_lattice.json`.

## Stage 2 (блок 2.3): игольная антенная решётка ствола + апертура в матрице веса

Отчёт — [`stage2/docs/STAGE2_NEEDLES.md`](stage2/docs/STAGE2_NEEDLES.md). 60 игл (толщина π/1200 → 2.5 м, длина
π/30 → 50 м на 2π-торе репозитория) вдоль ствола вихря от земли до верха,
ось — наблюдаемый якорь радара. Считывание — через апертурную матрицу веса
`W_ap` (среднее трилинейного семплера репозитория по цилиндру иглы) и через
точечную `H`; реконструкция ствола (центроид, наклон, блуждание), антенная
матрица `G = H_state A H_stateᵀ` через матрицу Stage 8, опциональная
недаврирующая обратная связь (выключена). Лестница 24→48→96 на один
физический горизонт 1.206 с: блуждание 405.6 → 381.4 → 375.1 м (порядок
~1.95), дисковая часть апертуры на чётных сетках точно невидима, весь
апертурный сигнал — от 50-метрового тела иглы. Артефакты:
`stage2/data/stage9_needles.json/.npz`, `stage2/data/stage9_needle_ladder.json/.npz`.

```bash
python stage2/run_needles.py --grid 24 --steps 24   # протокол v1
python stage2/run_needles.py --ladder 48,96         # апертурная лестница
python stage2/run_needle_derivation.py --ladder 24,48,96   # кирпич 3: вывод+аудит
PYTHONPATH=. python -m pytest stage2/tests/test_lattice.py -q                   # тесты решётки
PYTHONPATH=. python -m pytest stage2/tests/test_needles.py -q                   # тесты игл (13)
PYTHONPATH=. python -m pytest stage2/tests/test_needle_derivation.py -q         # тесты вывода (17)
```

**Кирпич 3: аналитический вывод констант и аудит «не от балды ли»** —
`needle_derivation.py`.  Апертурная матрица веса перестроена в замкнутой
форме (точный интеграл кламп-палатки сэмплера; на committed-лестнице
совпадение с квадратурой кирпича 2 до 1.7e-16 / 3.1e-03 / 1.6e-03).
Доказано и проверено тестами: точная укладка `N·ℓ = 2π` (π/30 ⇔ N=60 —
один выбор), тождество включения `n* = N = 60` (лестница 48→96 — единственная
пара committed-ступеней, брактующая его), точная невидимость диска на чётных
сетках (радиус выпадает из матрицы, запас 12.5× на rung 96), переход
«точечный пробник → антенна» по доле `n/N` (измерено 0.414/0.4, 0.793/0.8,
1.000/1.6), нулевая мода `m = N = 60` непрерывного sinc-фильтра (за Найквистом
всех committed-ступеней), обусловленность грамм-матрицы κ(60) = 2.40 на
rung 96, ошибка реконструкции ствола при N=60 ≈ 0.3%.  Аудит честно делит:
**две степени свободы дизайна** (N=60 и радиус/длина 1/20) и всё остальное —
аналитические следствия; кандидаты-постулаты (Найквист, порог невидимости)
вычислены и отклонены с сообщением их ответов.  Артефакты:
`stage2/data/stage9_needle_derivation.json/.npz`.  Отчёт — раздел 7
[`stage2/docs/STAGE2_NEEDLES.md`](stage2/docs/STAGE2_NEEDLES.md).
