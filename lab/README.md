# PHI·GYRE — исследовательская лаборатория (прототип)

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
python -m unittest discover -s tests -v
```

Тесты проверяют золотое отношение, дивергентность начального поля и проекции,
конечность RK2-шага, измерение гиревого кика и CSV-экспорт.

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
├── solver.py                  # NumPy pseudo-spectral core, phi seed, Bθ, diagnostics
├── boussinesq.py              # dimensionless coupled velocity/buoyancy extension
├── compressible.py            # Stage 3: conservative compressible ideal-gas branch
├── atmospheric_fv.py          # Stage 4/5 + Stage 6: SI finite-volume prototype with sounding/Coriolis/split-kappa
├── unified/                   # Stage 6: sounding/radar access layer, unified experiment driver, STAGE6_UNIFIED_REPORT.md
├── run_experiment.py          # CLI и control/gyre comparison
├── run_boussinesq_studies.py  # Boussinesq grid/dt sensitivity studies
├── run_les_studies.py         # LES on/off studies
├── run_compressible_studies.py# Stage 3 DNS/LES comparisons
├── run_stage4_studies.py      # Stage 4 finite-volume studies
├── run_stage5_studies.py      # Stage 5 atmospheric dynamics studies
├── run_stage5_validation.py   # Stage 5 controlled validation experiments
├── run_stage5_validation2.py  # Stage 5 validation round 2
├── MODEL_SCOPE.md             # scope and development status of the physical model
├── STAGE*.md                  # per-stage reports
├── static/                    # index.html, styles.css, app.js (no CDN)
├── tests/                     # solver/boussinesq/compressible/atmospheric tests
├── data/                      # committed reference NPZ fields
└── requirements.txt
```

### Повторяемые численные проверки расширения

```bash
python -m unittest discover -s tests -v
PYTHONPATH=. python -m pytest tests -q          # полный набор (63 теста)
python run_boussinesq_studies.py
python boussinesq.py --grid 16 --steps 40 --dt 0.001 \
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
python run_boussinesq_studies.py   # writes data/boussinesq_sensitivity.json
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

## Stage 6: влажная физика, шторм-относительный фрейм и forward-оператор (максимум физики)

Вехи R2–R4 (`docs/ROADMAP.md`) реализованы поверх неизменного сухого ядра;
отчёт — `STAGE6_REPORT.md`, протоколы коммитятся скриптами.

**Влажная SI-ветка** (`unified/moisture.py`, класс
`MoistAtmosphericFiniteVolume`): пар из наблюдённой точки росы
(Bolton/Tetens `e_s = 611.2 exp(17.67(T−273.15)/(T−29.65))`),
влажная плавучесть `β = (1+r_v+r_c)/(1+r_v/ε)` с пересчитанной well-balanced
поправкой (покой — точное дискретное равновесие, RHS 2.3e-20), тёплая
Kessler-подгонка насыщения со скрытой теплотой
`L_v = (2500.8 − 2.36(T−273.15))·1e3` Дж/кг, консервативный перенос воды.
Только тёпые облака: без льда, без седиментации; масса пара входит в
плавучесть через β, а не в динамическую плотность.

```json
{ "branch": "atmospheric_fv", "config": { "grid": 24, "moisture": true,
  "condensation": true, "ambient_wind": true,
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
`unified/run_stage6_r2_r3.py`): геометрия луча 4/3-R⊕, радиальная проекция,
фолдинг Найриста, общая полярная сетка (720×380) и одинаковый оператор сдвига
для обеих сторон; P1/P2/P5 получают `comparable=true` в
`empirical/data/curated/stage6_r3_comparison.json` (куплет 0.4752 против
0.4331 с⁻¹; пик 26.089 против 26.0 м/с; дрейф якоря 355 м < 1000 м), P3/P4
остаются false с обоснованием. CI-ассерция —
`empirical/tests/test_stage6_comparability.py`.

**R4-конвейер** (`run_stage6_studies.py`): лестница сеток (по умолчанию
24→32; `--full` — 48→64→96, часы счёта), dt с фиксированным горизонтом,
ансамбль ±10 % по `velocity_scale_ms`, контроль Кориолиса, GCI-таблица
(p = 2, Fs = 1.25) без заявления о сходимости:

```bash
python run_stage6_studies.py --ladder 24,32 --steps 12   # быстрая лестница
python run_stage6_studies.py --full                      # полная по ROADMAP
```

**UI**: ветка `atmospheric_fv` полностью управляема из браузера — пресет
Moore-2013 (кнопка «Пресет Moore-2013» собирает конфигурацию R1+R2 из
коммитов), SI-метрики (макс. скорость м/с, влага у земли г/кг, водозапад мм,
конденсат г/кг), выбор слайса ωz / |u| / w / q_v.
