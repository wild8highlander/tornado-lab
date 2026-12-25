# tornado_master_equation_lab/ — conical master-formula laboratory

> **Задача — заморожена (справочный материал).** Независимая коническая лаборатория мастер-формулы — исходная исследовательская запись с закоммиченными протоколами и фигурами.
>
> Канонический дом мастер-формулы — [`../../lab/`](../../lab/README.md); индекс задач — [`../README.md`](../README.md). Активный тестовый набор — 33 теста в [`../../lab/tests/`](../../lab/tests/README.md).

Independent research package that develops the **tornado master formula**
(`PHI-GYRE`) through a full step-by-step 3D pipeline:

1. **Conical trunk** `r_c(z)` instead of a constant-radius cylinder.
2. **Lateral cylinder operator** `S_cyl` that turns the trunk into a conical
   construction.
3. **Top-down piercing cylinder** `S_pierce` with counter-directed phase
   flows.
4. **Needles ("rivets and screws")** with parabolic particle lift and secondary
   vorticity sites at angles `π/30` (`6.0°`) and `π/1200` (`0.15°`).
5. **Mirror hyperbolas in `(x, y)`** (`Ψ_hyp(x,y,z) = Λ(z)xy`): streams from
   above (`xy>0`) and below (`xy<0`) entering the second (piercing) cylinder,
   separating two regimes — **core amplification/expansion** versus **lateral
   drift and needle erosion**.
6. **Superimposed lattice operator** `A ∈ R^{3N×3N}` (`scipy.sparse.csr_matrix`)
   with its real eigenvalue spectrum and abscissa `σ_max`.

Later modules extend the package to v7: debris lift and throat thinning, the
three Newton laws on a coupled 6N matrix, EM diagnostics and an empirical
scorecard, a stretched ground-layer grid, and radar-profile abscissa retention.

## Honest scope boundary

The package strictly separates:

- **Verified mathematical identities:**
  - exact axial vorticity `ζ(0,z) = 2√e·u_max(z)/r_c(z)` (restores the factor
    `√e ≈ 1.6487` missing in the original PDF);
  - cyclostrophic balance
    `Δp(r,z) = −(e ρ_s u_max²(z)/2) e^{−r²/r_c²(z)}`;
  - norm preservation of the corrected Rodrigues increment
    `ΔB_θ[u] = B_θ[u] − u`;
  - divergence-free 3D needle coupling via `δu = ∇ × A` (`~1e-16`);
  - exact 2D divergence-free mirror hyperbolas (`∂x ux + ∂y uy = 0`, `~1e-15`);
  - real spectrum of the sparse Jacobian matrix `A` with residual check
    `‖Av − λv‖/‖v‖`.
- **Research hypotheses / parameterizations (need real-data checks):**
  - the lateral cylinder envelope `W_cyl(r,z)` and the cone coupling
    `cyl_cone_coupling`;
  - the piercing descending channel profile `S_pierce`;
  - the preferred particle twist angles `π/30` and `π/1200` (the sweep shows a
    smooth linear response with no built-in resonance);
  - the needle survival index threshold `S_needle(z)` against lateral drift.

## Layout

```text
tornado_master_equation_lab/
├── README.md                  this file
├── RESEARCH_ROADMAP.md        five research directions inside the master formula (RU)
├── requirements.txt           numpy, scipy, matplotlib
├── master_lab/                library
│   ├── config.py              parameters and configuration
│   ├── master_equation.py     conical master formula evaluation and needle summary
│   ├── cone_profile.py        conical trunk profile
│   ├── lateral_cylinder.py    lateral cylinder operator S_cyl
│   ├── piercing_cylinder.py   piercing cylinder operator S_pierce
│   ├── needles_twist.py       3D parabolic needles and twist sensitivity
│   ├── mirror_hyperbolas.py   mirror hyperbola field and regimes
│   ├── lattice_operator_3d.py sparse 3N Jacobian, spectrum and abscissa
│   ├── lab_3d.py              full 3D laboratory (regimes A and B)
│   ├── debris_lift_module.py  dust cloud, effective viscosity, lift, pressure, throat thinning
│   ├── newton_balance.py      three Newton laws and coupled 6N matrix
│   ├── em_diagnostics.py      electromagnetic diagnostics
│   ├── empirical_benchmark.py empirical scorecard
│   ├── stretched_lattice_v6.py stretched ground-layer lattice
│   └── radar_profile_ingest.py radar profile CSV ingest
├── scripts/                   runnable drivers + export_app_reference.py (see table below)
├── data/                      radar-profile CSV format + synthetic envelopes (see data/README.md)
├── results/                   01–12 figures, protocols, twist sensitivity CSV
└── tests/                     test suite of the package (removed in the freeze; see ../../lab/tests/)
```

## Scripts and outputs

Run every script from the repository root; outputs are written into `results/`.

| Script | What it computes | Outputs |
|---|---|---|
| `scripts/run_research.py` | Base run: cylinder, cone + lateral cylinder, full counterflow with needles; twist sensitivity sweep | `research_protocol.json`, `twist_sensitivity.csv`, `01_cone_and_lateral_cylinder.png`, `02_needles_parabolic_3d.png`, `03_twist_angle_sensitivity.png` |
| `scripts/run_3d_lab.py` | Full 3D lab: mirror hyperbolas + matrix operator + Regime A vs Regime B | `lab_3d_protocol.json`, `04_mirror_hyperbolas_xy.png`, `05_full_3d_lab_scene.png`, `06_lattice_spectrum_and_regimes.png` |
| `scripts/run_debris_lift_lab.py` | Dust cloud `C_dust`, effective viscosity `ν_eff`, lift force, lift pressure, throat thinning | `debris_lift_protocol.json`, `07_debris_cloud_and_throat_thinning.png` |
| `scripts/run_newton_audit.py` | Newton laws 1–3 and the coupled 6N air↔particle matrix | `newton_audit_protocol.json`, `08_newton_three_laws_audit.png` |
| `scripts/render_cinematic_scene.py` | Cinematic v5-vs-empirical motion scene | `09_cinematic_comparison.mp4`, `09_cinematic_poster.png` |
| `scripts/run_v5_full_benchmark.py` | v5 EM diagnostics + honest empirical scorecard | `v5_em_empirical_protocol.json`, `10_em_diagnostics_and_scorecard.png` |
| `scripts/run_v6_corner_flow_experiment.py` | v6 thin ground layer `z_trans = 20 m` with uniform vs stretched z grid | `v6_corner_flow_protocol.json`, `11_v6_stretched_ground_layer.png` |
| `scripts/run_v7_radar_abscissa.py` | v7 abscissa retention on radar profiles (DOW/RaXPol CSV) | `v7_radar_abscissa_protocol.json`, `12_v7_radar_profile_and_abscissa.png` |
| `scripts/export_app_reference.py` | Evaluates the conical SI functions for the browser port | `tasks/app/src/physics/master_equation.reference.ts`, `results/app_reference.json` |
| `scripts/export_conjugate_reference.py` | Evaluates `S_cyl`, `S_pierce`, counter-flow and `δu = ∇×A` for the browser port | `tasks/app/src/physics/conjugate_operators.reference.ts`, `results/conjugate_reference.json` |
| `scripts/export_atmospheric_fv_reference.py` | Evaluates the dry 8³ finite-volume core for the browser port | `tasks/app/src/physics/atmospheric_fv.reference.ts`, `results/atmospheric_fv_reference.json` |

```bash
python3 -m pip install -r tasks/tornado_master_equation_lab/requirements.txt

# from the repository root
python3 tasks/tornado_master_equation_lab/scripts/run_research.py
python3 tasks/tornado_master_equation_lab/scripts/run_3d_lab.py
python3 tasks/tornado_master_equation_lab/scripts/run_debris_lift_lab.py
python3 tasks/tornado_master_equation_lab/scripts/run_newton_audit.py
python3 tasks/tornado_master_equation_lab/scripts/render_cinematic_scene.py
python3 tasks/tornado_master_equation_lab/scripts/run_v5_full_benchmark.py
python3 tasks/tornado_master_equation_lab/scripts/run_v6_corner_flow_experiment.py
python3 tasks/tornado_master_equation_lab/scripts/run_v7_radar_abscissa.py

# browser-port reference (after any change to the conical formulas or defaults)
python3 tasks/tornado_master_equation_lab/scripts/export_app_reference.py

# tests (31)
cd tasks/tornado_master_equation_lab
PYTHONPATH=. python3 -m pytest tests -q
```

`run_v7_radar_abscissa.py --csv PATH` accepts a processed radar profile CSV
(format in [`data/README.md`](data/README.md)); the bundled synthetic envelopes
only exercise the pipeline. `RESEARCH_ROADMAP.md` (Russian) lists five open
research directions.

## Browser port and reference guard

The visual console in [`../../app/`](../../tasks/app/README.md) ports the conical SI
subsystem (`config.py`, `cone_profile.py`, `lateral_cylinder.py`,
`debris_lift_module.py`, `needles_twist.py`) to TypeScript.
`scripts/export_app_reference.py` evaluates the original Python functions for
the default control vector and four variants and writes
`tasks/app/src/physics/master_equation.reference.ts` plus `results/app_reference.json`.
`tests/test_app_reference.py` regenerates the payload and fails if either
committed file is stale; the TypeScript self-test compares 440 browser values
with the reference and checks the exact identities (including the `2√e` axial
vorticity against the legacy `2u_max/r_c` value).

## Module highlights

- **v3 debris lift** (`debris_lift_module.py`): dust cloud with pickup at the
  ground, upward lift and centrifugal ejection ("weak echo hole"); effective
  mixture viscosity `ν_eff = ν0(1 + k_ν C_dust)`; upward lift force from screw
  needles; pressure redistribution and thinning of the lower trunk near the
  ground.
- **v4 Newton audit** (`newton_balance.py`): inertia test
  `‖A_int 1_α‖_∞ = 0` along x, y, z; RMS load decomposition by acceleration
  contributions (advection/hyperbolas, pressure gradient, viscosity, Coriolis,
  needles/particles); action = reaction on the coupled 6N matrix with
  `1^T K_pair = 0` and `F_ab + F_ba = 0` to machine precision.
- **v5 EM diagnostics + scorecard**, **v6 stretched ground layer**, **v7 radar
  profiles**: see the scripts and the honest-boundary notes in each committed
  protocol (`honesty_notice`, `honest_finding` fields).

## Results files

- Figures `01_cone_and_lateral_cylinder.png` … `12_v7_radar_profile_and_abscissa.png`
- Protocols `research_protocol.json`, `lab_3d_protocol.json`,
  `debris_lift_protocol.json`, `newton_audit_protocol.json`,
  `v5_em_empirical_protocol.json`, `v6_corner_flow_protocol.json`,
  `v7_radar_abscissa_protocol.json`
- Data table `twist_sensitivity.csv`
- Browser reference `app_reference.json` (consumed by `tasks/app/src/physics/master_equation.reference.ts`)

## Limitations

The package is a theoretical/research construction. Verified identities are
tested; parameterizations and closures (lateral envelope, piercing profile,
twist angles, needle survival threshold, EM layer) are declared hypotheses, not
measurements of a real tornado. Radar envelopes in `data/` are synthetic unless
a user supplies real DOW/RaXPol/PAR CSV data. See the `honesty_notice` fields in
the committed protocols and the root [`../../docs/MODEL_SCOPE.md`](../../docs/MODEL_SCOPE.md).

## v8 — баланс давления по зондированию OUN (опционально)

Из корня репозитория:

```bash
python3 tasks/tornado_master_equation_lab/scripts/run_sounding_balance.py
python3 -m pytest tasks/tornado_master_equation_lab/tests/test_sounding_balance.py -q
```

Вызов `evaluate_si_conical_master(cfg, sounding_utc='2013-05-20T18:00:00Z')`
добавляет `sounding_balance`: `background`, `delta_p`, `metrics` и `r_funnel`.
Общие `delta_p_min_pa` и `r_funnel` используют новый расчёт. `cone` и
`cyclostrophic_residual_pa_per_m` остаются контролем чистого конуса. Без
`sounding_utc` поведение не меняется. Нельзя совмещать с `enable_c_hold`.

**Данные.** Из `empirical/data/curated/moore_soundings.csv` берутся уровни
OUN 72357 за 20 мая 2013, 12 или 18 UTC. Линейная интерполяция по высоте AGL
без экстраполяции. Из давления, температуры и отношения смеси w (кг/кг)
получаем `Tv=T(1+w/0.622)/(1+w)` и `ρ₀=p/(287.05 Tv)`. Это окружающая среда,
не измерение полей внутри торнадо. Ветер задаёт модель, не радиозонд.

**Уравнения.** Для полной скорости конуса, бокового и пронзающего цилиндров
задаём `D = u_r ∂r + u_z ∂z`. Считаем фон гидростатически компенсированным,
плотность фиксируем на уровне `ρ₀(z)`; это не перенос плотностной поправки T1.
В стационарном невязком приближении без Кориолиса и добавочной плавучести:

```text
F_r = ρ₀ (u_θ²/r − D u_r),    F_z = −ρ₀ D u_z
p' = argmin ∫ [(∂r p' − F_r)² + λ(∂z p' − F_z)²] r dr dz / ρ₀
```

`p'(R_max,z)=0`, на остальных границах естественные условия вариационной задачи.
На оси `F_r=0` по симметрии. Производные давления — разности между соседними
узлами, силы усредняются на рёбра. Вес — объём кольца, делённый на плотность.
Решается разреженная система нормальных уравнений. Исходный контроль —
неизменённое давление конуса, без навязывания ему нового условия на внешнем радиусе.

`results/v8_sounding_balance.json` сравнивает `λ=1` и `λ=2`. Второй вес выбран
по этим же расчётам для уменьшения обеих компонент, а не по внешней валидации.
В **оценке** `relative_joint` всегда `λ=1`: норма ошибки градиента делится на
норму F с теми же весами. `centred_relative_joint` проверяет результат центральными
разностями во внутренних узлах. RMS компонент в Па/м. Давление не может устранить
неградиентную часть F. Здесь не решаются непрерывность, азимутальный импульс,
энергия и эволюция во времени; уменьшение ошибки не доказывает устойчивость.

**Конденсация.** Вместо единственного порога 850 Па берётся приближение Bolton
`T_LCL=56+1/(1/(Td−56)+ln(T/Td)/800)` (K), далее сухая адиабата до насыщения:
`Δp_LCL=p[1−(T_LCL/T)^(1004/287.05)]`. Радиус — первое пересечение порога
от оси (линейная интерполяция). При 30 м/с оба профиля не дают связанного с осью
насыщения; ноль не означает отсутствия вихря. Это локальная диагностика, без
переноса конденсата и скрытой теплоты.

## v9–v11, v13 — иглы, винтовой подъём и конусные моды

Из корня (нужен также модуль T1 из `tasks/lab_stages/tornado_state.py`):

```bash
python3 tasks/tornado_master_equation_lab/scripts/run_screw.py
OPENBLAS_NUM_THREADS=1 python3 -m pytest tasks/tornado_master_equation_lab/tests/test_screw.py -q
```

`results/screw_protocol.json` — измерения, `results/screw_paths.html` — автономный
просмотр траекторий (перетащить для поворота). Это контролируемые расчёты на
общем фоне, **не** единая нелинейная временная интеграция v8–v13. v8 остаётся
отдельным аудитом давления. v12 (скрытая теплота) и поправка Б не менялись.

### v9. Что входит в массовый поток

`master_lab/mass_flow.py` вызывает T1 на центрах ячеек OUN 12 UTC. Берётся
только ρ из `build_warm_core_state` с постоянным радиусом 35 м как опорная
плотность; конусный ветер строится отдельно. Это не гарантия совместного
баланса давления и нового ветра. Все компоненты `assemble_full_3d_state`,
включая гиперболы, и `survival_3d × curl A` вычислены на одних координатах.
Контроль off исключает curl, но не меняет геометрию и коэффициенты обмена.
24 очага с seed=42; σ=45 м — заданная ширина сглаживания, не размер обломка.

При фиксированной плотности требуется Dm=0, m=ρu. Даже при div curl A=0
переменные ρ и survival влияют на дивергенцию. D — разность усреднённых
потоков на гранях; шесть внешних граней закрыты. Проекция минимизирует
евклидову норму изменения m: `m* = m − Dᵀ(DDᵀ)⁺Dm` (тензорное разложение,
нулевая средняя потенциала). Это не уравнение для физического давления.
В 32³ поправка составляет **70% нормы исходного потока**: приток замыкается
внутри ящика, а не через внешнюю границу. Машинный ноль Dm* характеризует
проекцию, не точность исходного вихря. Поток через среднюю плоскость в JSON
учитывает только положительную часть, суммарный знаковый поток нулевой.

### v10. Винтовая траектория не предписана

`master_lab/screw.py`: `L=x u_y−y u_x`, `∂t(ρL)+D(m* L_upwind)=0`.
Поток m* заморожен, интегратор SSP-RK2, CFL ≤0.8. Это перенос без внешнего
момента, не полное уравнение углового момента неосесимметричного потока.
Трассеры интегрируются средней точкой с трилинейной интерполяцией, исходными
u_r,w и обновлённым u_θ=L/r. Высота старта 60 м, радиус 35 м. Шаг винта —
подъём, делённый на число оборотов развёрнутого азимута (в среднем только
поднимающиеся трассеры с |обороты|>0.1). При выходе за центры крайних ячеек
траектория исключается. Сравнение на 32³, 40³, 48³ — чувствительность, не
доказательство сходимости. Вблизи оси деление на r усиливает ошибки переноса:
на 32³ изменения u_θ достигают ~52 м/с. Не интерпретировать как прогноз порывов.

### v11. Гипотеза «штопора»

Отдельный начальный обмен длительностью 2 с на поле v9. 6N **скоростей**
(сначала воздух, затем частицы, по блокам x,y,z), а не равные массы старого
обмена. Начальная скорость частиц `(0.85u_x,0.85u_y,0.75w)`, массовая нагрузка
ε=0.05. `t=cos(30°)e_θ ± sin(30°)e_z`, `K=survival (I+t tᵀ)/3 с`.
Контроль отключает только θ–z члены. Знак меняет направление связи. Это модель
анизотропного сопротивления, не доказанное свойство реальной пыли.

```text
du/dt = ε K(v−u),   dv/dt = K(u−v)
d(u+εv)/dt = 0,     dE/dt = −ρ ε (u−v)ᵀ K (u−v) ≤ 0
```

Используется действие матричной экспоненты. Обмен переносит и осевой момент,
но не создаёт энергию. Нет осаждения, переноса концентрации, гравитации частиц
или расчёта их высоты. Средние в ядре — по ячейкам r<r_c(z).

### v13. Отдельные решения линеаризованной задачи

`master_lab/cone_modes.py`: на каждом фоне (цилиндр, линейный, smooth_tanh)
строится свой 3D-оператор `−U·∇δu − δu·∇U + νΔδu + Coriolis`, транспорт
частиц с ν=6 м²/с и обмен v11. Возмущения нулевые вне ступенчатой маски
r<1.6r_c(z) и на крайних слоях. Маска — исследовательская граница, не стенка
реальной воронки. В переменных √ρ δu и √(ερ) δv разрешённое подпространство
воздуха задаётся ядром `D√ρ`; частицы не ограничены. Решение по моде
`δq(t)=Re[v exp(λt)]` после проекции Галёркина. Считается весь спектр малой
матрицы, проверяются невязки и ограничение массы. Отдельный ящик 360×360×300 м,
12×12×10, до 400 активных узлов. Геометрия меняет и маску, и фон.

Знак Re λ зависит от сетки, вязкости и границ. При ν=6 м²/с в линейном конусе
с иглами есть растущие моды, при 18 м²/с их нет. Это локальная линейная
диагностика замороженного состояния. Она не исключает переходный рост и не
заменяет решение нестационарной нелинейной задачи Навье–Стокса.

## v14 — динамическая винтовая воронка

Из корня репозитория:

```bash
python3 tasks/tornado_master_equation_lab/scripts/run_dynamic_funnel.py
OPENBLAS_NUM_THREADS=1 python3 -m pytest tasks/tornado_master_equation_lab/tests/test_dynamic_funnel.py -q
```

`results/dynamic_funnel.json`: пять временных серий и три проверки чувствительности.
`results/dynamic_funnel.html`: автономный просмотр профиля и 16 трассеров. В отличие
от v10, меняются все три компоненты скорости воздуха и частиц. Начальные поля —
T1 (плотность), конус, цилиндры, гиперболы и, если включены, 24 очага curl A с
σ=45 м, seed=42. Они не подмешиваются заново на каждом шаге. Окружающий профиль
OUN 12 UTC, ящик 400 × 400 × 480 м, 32 × 32 × 16, закрытые грани. Это другой
домен и интегратор, поэтому результаты нельзя напрямую склеивать с v10.

### Уравнения и порядок обновления

`master_lab/dynamic_funnel.py` решает редуцированную задачу. Плотность ρ из T1,
массовая нагрузка ε и поле интенсивности обмена фиксированы в пространстве и
времени. Гидростатический фон считается скомпенсированным. Для m=ρu, Dm=0:

```text
F = −div(m ⊗ u) + div(ρν grad u) + ρ C(u) + ερ K(v−u)
π = −(DDᵀ)⁺ D F,   ∂t m = F + Dᵀπ
∂t v = −(v·∇)v + 6 Δv + K(u−v)
```

`−Dᵀ` — дискретный градиент, π в Па с нулевым средним. Это динамическое
давление вместо повторной статической подгонки v8: одновременное наложение
обоих давлений дублировало бы силу. Потоки импульса на внутренних гранях общие,
центральные, с вязкостью 18 м²/с; внешние потоки нулевые. Для скорости частиц —
разность против потока и диффузия 6 м²/с, нулевые внешние разности. Начальная
скорость частиц (0.85uₓ,0.85uᵧ,0.75u_z) задаётся единожды. Связь v11 (τ=3 с,
β=30°) действует на обе фазы на обеих стадиях SSP-RK2. При ε=0 частицы не влияют
на воздух. Контроль шага ограничивает сумму оценок переноса, диффузии и обмена;
это защита от заведомо большого dt, не доказательство устойчивости.

Осевой момент переносится через компоненты импульса; `L=xu_y−yu_x` измеряется
после шага, а не переносится второй раз по v10. Нулевой суммарный момент внешних
сил не предполагается: есть стенки, Кориолис и вязкость. Дискретная схема не
гарантирует точное сохранение L. Подъём — среднее изменение z воздушных трассеров,
старт на r=35 м, z=60 м; интерполяция поля трилинейная, траектории RK2.

### Как определяется радиус

На каждом z среднее uθ берётся по 64 углам относительно исходной оси с шагом по
радиусу min(dx,dy)/4. Положение максимума уточняется локальной параболой. Выход
пика на край диапазона останавливает расчёт. При нескольких максимумах возможны
скачки, при сносе оси — смещение оценки. Это радиус вращения, не свободная
граница конденсата. Форма следует за скоростями и обновляет маску спектральной
задачи, но не навязывает скорость или дополнительную силу. В режиме base на всех
61 снимках v13 использует текущие u, v и r_c, окно 12 × 12 × 6 у основания и
маску r<1.15r_c. Это отдельная локальная линеаризация v13, не точный якобиан
шага v14. Спектр не подстраивает вязкость. Контрольные случаи — без спектра.

### Измерения и ограничения

За 6 с на 75 м r_c меняется 43.05 → 36.88 м, пик средней uθ 24.11 → 21.48 м/с;
на 345 м r_c меняется 83.59 → 93.53 м. Без игл итоговый радиус на 75 м 46.11 м.
Отклик на нагрузку не предполагается линейным: при ε=0.15 радиус 39.09 м.
Изменение знака или величины эффекта не универсально. Без перекрёстной связи
θ–z получаем 36.86 м: отличие меньше чувствительности к сетке. В `fine_xyz`
(48 × 48 × 24) значения на 75 и 345 м интерполируются по высоте. Нужны более
длинные прогоны, проверка открытых границ и концентрации частиц. Нет уравнения
тепла, скрытой теплоты, осаждения, обратной эволюции ρ и геометрии реального
конденсата. Не использовать как прогноз торнадо.

## v15 — вихревые нити без заданного числа и амплитуды

Из корня репозитория:

```bash
python3 tasks/tornado_master_equation_lab/scripts/run_resolved_needles.py
OPENBLAS_NUM_THREADS=1 python3 -m pytest tasks/tornado_master_equation_lab/tests/test_resolved_needles.py -q
```

`results/resolved_needles.json` — пять 15-секундных экспериментов; `results/resolved_needles.html`
— автономный просмотр Q на высоте 30 м в широкой области и число обнаружений на всех сетках.
Для изображения Q используется 16 цветов с насыщением при ±0.004 с⁻²; измерения
выполняются на исходном трёхмерном поле до квантования. `objects` — основной порог,
`thresholds` — отдельные треки и ряды численности; `objects_by_q` — дополнительные
данные визуализации широкой области. Временные метки через 0.3 с, включая t=0.

**Динамика.** Вызов `simulate(needles='resolved', observer=...)` выбирает v15.
Для совместимости `True` сохраняет засев v14, `False` — старый контроль без curl,
но с эмпирическим коэффициентом сохранности в сопротивлении. В v15 нет генератора
очагов, случайных затравок или подкрутки сил по числу объектов. Для 6N-обмена
множитель survival заменён единицей (однородное базовое сопротивление). Остаются
начальный конус, цилиндры, гиперболы, T1, фиксированная нагрузка 5 %, ν=18 м²/с,
OUN 12 UTC, закрытый ящик. Это не самозарождение главного вихря из покоя.

Отдельного массива искусственных нитей нет: ω=curl u живёт в самом решении v14.
Растяжение и перенос входят через нелинейный перенос импульса, сглаживание — через
вязкость. Второй член растяжения в RHS не добавляется, иначе эффект удвоится.
Измеренная `stretch_s1` = среднее по ячейкам объекта `ωᵀ(∇u)ω/|ω|²` — вклад
растяжения вдоль завихренности, **не** полная производная log|ω|: остаются
дивергенция скорости, бароклинность, вязкость и силы. Изменение длины области
выше порога не эквивалентно изменению длины материальной линии.

**Критерий отбора** (`master_lab/resolved_needles.py`). Для A=∇u используем
`Q_rot=−tr(A²)/2=(||skew A||²−||sym A||²)/2`. Это избыток вращения над деформацией,
не полный второй инвариант при ненулевом div u. Внешний слой исключён. Находим
связные по граням области Q_rot>Q₀. Отбрасываем компоненты меньше 16 ячеек и
пересекающие центральную ось в пределах диагонали горизонтальной ячейки.
По ковариации центров с поправкой diag(h²/12) требуется отношение главных
среднеквадратичных размеров ≥3 (первый ко второму). Проекция средней ω на
длинную ось по модулю ≥0.65 среднего |ω|. Это позволяет отклонить сдвиг и
поперечные структуры, но может пропустить изогнутые или слившиеся со стволом нити.
Длина — размах проекции на главную ось с учётом размера ячейки. Ось для экрана —
центры групп поперечных сечений, не интегральная линия ω. Сопоставление между
соседними снимками по максимальной сумме IoU, порог 0.2, один к одному. Нет
восстановления пропусков, разделений или слияний. Номера локальны для порога и
прогона. Первый и последний кадр — обнаружение и потеря признака, не доказанные
рождение и разрушение вихря. Минимальные расстояния до границ в слоях сохранены.

**Проверка чувствительности.** Q₀ = 0.00075, 0.001, 0.00125, 0.002 с⁻² на одних
и тех же скоростях. При 0.001 на 40×40×24 (400×400×480 м), с половинным dt и
на 48×48×32 совпадений нет. В области 600×600×480 м при том же шаге 10×10×20 м
есть пары в 0.9–1.2 и 3.0–3.3 с рядом с дном; на 60×60×48 при шаге по времени
0.05 вместо 0.075 с они не воспроизводятся. Смена ширины меняет также начальную
проекцию и охват бокового цилиндра. Критерий минимального объёма в ячейках зависит
от разрешения. Доказательств устойчивых независимых вторичных нитей в этих опытах нет.

## v16 — самозарождение вихревых нитей через пограничный слой и бароклинную неустойчивость

Название обозначает проверяемую гипотезу, а не установленный механизм. Запуск из корня:

```bash
python3 tasks/tornado_master_equation_lab/scripts/run_boundary_birth.py
OPENBLAS_NUM_THREADS=1 python3 -m pytest tasks/tornado_master_equation_lab/tests/test_boundary_birth.py -q
```

`master_lab/boundary_birth.py` использует оператор v14 и детектор v15. Ни затравок
игл, ни подстройки силы по числу обнаружений. Базовый конус и цилиндры остаются.
`results/boundary_birth.json` — протокол, `results/boundary_birth.html` — автономное
сравнение. Время 0–9 с с шагом записи 0.3 с. OUN 12 UTC, закрытая область
600×600×480 м. В основном опыте 60×60×24, dt=0.075 с; повтор с половиной dt,
а также контроль и совместный случай на 60×60×48, dt=0.05 с. Во всех вариантах
ν=18 м²/с, коэффициент диффузии скаляра 6 м²/с, нагрузка 5 %. Контроль без новых
сил повторяет v15 в режиме resolved. Для каждой стадии SSP-RK2:

### A. Поверхностное трение

Нейтральный логарифмический профиль с z₁=Δz/2, κ=0.4, z₀=0.1 м (сценарная
шероховатость); при z₀=0 трение выключено. `Cd=(κ/log(z₁/z₀))²`. Напряжение
`τ=−ρ₀ Cd |u_h| u_h` [Па] прикладывается как `τ/Δz` к горизонтальному импульсу
первого слоя до проекции. Мощность `Σ τ·u_h Δx Δy ≤ 0`. В JSON `shear_rms_s1`
измеряет RMS разности горизонтальных скоростей двух нижних слоёв, делённой на Δz.
На другой сетке меняются высоты срезов и Cd: сравнивайте с её собственным контролем.
Это параметризация поверхности, не разрешение вязкого подслоя.

### B. Динамическая аномалия плотности

При фиксированной опорной плотности ρ₀ из T1 переносится χ=δρ/ρ₀:

```text
χ(t=0) = −(ΔT/300 K) tanh(w₀/(3 м/с)) exp(−r²/R_pierce²)
∂t(ρ₀χ) = −div(ρ₀ u χ) + div(ρ₀ κχ grad χ),   D(ρ₀u)=0
F_z = −ρ₀ g χ,   curl(−g χ e_z) = (−g ∂yχ, g ∂xχ, 0)
```

ΔT=3 K — масштаб на каждый знак, а не измеренная разность температур. Начальный
контраст задаётся один раз; область подъёма легче, опускания — тяжелее. Далее
консервативная схема против потока, центральная диффузия, нулевой поток через
стенки. Скаляру не добавляются источники от детектора. `anomaly_mass_error_kg` —
абсолютное изменение интеграла ρ₀χ. `div_max` относится к опорному массовому потоку.

Плавучесть активно меняет скорость. Отдельно `baroclinic_rms_s2` вычисляется как
RMS модуля `∇ρ × ∇p / ρ²`, где ρ=ρ₀(1+χ), p=p_bg(z)+π и π — текущее давление
проекции. Это реконструкция, не дополнительная правая часть и не решение полной
сжимаемой термодинамики. При χ=0 эта диагностика может быть ненулевой из-за
фоновой стратификации и π. `buoyancy_curl_rms_s2` выделяет ротор добавленной
плавучести. Обе нормы измерены при r≤84 м без крайних слоёв по z. Нет скрытой
теплоты, переноса полной плотности в инерционных членах или постоянной подпитки холода.

### C. Растяжение против размывания

Для каждого кандидата v15 `a=min_width_m/2` — половина меньшей поперечной ширины
по ковариации с учётом размера ячейки; не расстояние до оси ствола. Подписанная
`Π=stretch_s1/(ν/a²)`. Этот показатель сопоставляет характерные скорости процессов,
не измеряет локальный лапласиан и не является условием образования вихря. При
отсутствии объектов Π не определена. Пороги Q₀ в `objects_by_q` следуют порядку
`thresholds`: 0.00075, 0.001, 0.00125, 0.002 с⁻². `wall_adjacent` отмечает касание
первого проверяемого слоя рядом с любой границей. При ширине порядка шага сетки
оценка a и, следовательно, Π особенно чувствительны к дискретизации.

### Итог эксперимента

На основном пороге 0.001 с⁻² в четырёх случаях на 24 слоях одинаковые пары
кандидатов в 0.9–1.2 и 3.0–3.3 с, у нижней границы. В совместном опыте max Π=0.136.
На 48 слоях при этом пороге кандидатов нет ни в контроле, ни с обеими силами.
На пороге 0.00125 с⁻² там есть два объекта уже при t=0. Это не свидетельство
нового рождения. Отрицательный результат ограничен этой областью, разрешением,
вязкостью, начальными условиями и коротким временем расчёта.

## v17 — масштабно-зависимая турбулентность и каскад вихревых нитей

```bash
# Из корня репозитория, включая lab/ и empirical/
python3 tasks/tornado_master_equation_lab/scripts/run_cascade.py
OPENBLAS_NUM_THREADS=1 python3 -m pytest tasks/tornado_master_equation_lab/tests/test_cascade.py -q
```

`master_lab/cascade.py` — отдельная ветка, `results/cascade.json` — 10 опытов,
`results/cascade.html` — автономный просмотр. Начальное поле конуса, цилиндров и
гипербол без игольных затравок; профиль OUN 12 UTC, T1, χ и условия v16, 5% нагрузки,
τ обмена 3 с. Контраст ±3 K — масштаб начального возмущения; `cold_off` и `fine_off`
выключают ОБА знака χ, а не только нисходящий поток. Наблюдения через 0.3 с до 9 с.

### Сетка, замыкание и контроль

Закрытая область 600×600×480 м. Для каждой координаты грани заданы как
`L [t − f sin(πt)/π]`, t равномерно от −1 до 1 по горизонтали (L=300) и от 0 до 1
по высоте (L=480). f=0.4 сгущает сетку у оси и земли, f=0 — равномерный контроль.
Сетка статическая: она не следует за отдельными нитями. На трёх сетках 36²×24,
48²×32, 60²×48 минимальный шаг (dx,dy,dz) ≈ (10,10,12), (7.5,7.5,9), (6,6,6) м.
Для этих сеток dt соответственно 0.05, 0.0375 и 0.025 с; также повтор первой с dt/2.
У внешних границ разрешение хуже. Нормальная масса на внутренней грани усредняется
из соседних узлов. Проекция D D* выполнена в объёмно-взвешенном скалярном произведении
через разделение переменных. Сетка учитывается в переносе, градиенте, толщине первого
слоя, PCA детектора и усреднениях. Порог размера детектора остаётся 16 ячеек;
перекрытие треков считается по индексам, не по физическому объёму.

На обеих стадиях SSP-RK2 пересчитываются `Sdev = sym(∇u) − I div(u)/3`,
`Δ = (dx dy dz)^(1/3)` локально и `μt = ρ₀ (Cs Δ)² sqrt(2 Sdev:Sdev)` посредством
`lab.master_equation.smagorinsky_eddy_viscosity`. `μmol=1.81e−5 Па с`, `νeff=(μmol+μt)/ρ₀`.
Cs=0.12 и отдельная проверка 0.16. Дискретная сила от `τ=2μeff Sdev` — минус
объёмно-сопряжённый оператор к используемому градиенту (трёхточечные производные).
Поэтому суммарная работа вязкости равна `−∫2μeff Sdev:Sdev dV`. В контроле `fixed`
заменяем только μeff на ρ₀·18; это не старый скалярный лапласиан v16. Параметры
диффузии частиц и χ не меняются. Нет динамической подстройки Cs или демпфирования
модели у стенок. Центральная схема не исключает ошибок на масштабе ячейки.

### Что означают графики

`T=ωx ∂x w + ωy ∂y w`, `S=ωz ∂z w`. В JSON есть RMS T и S [с⁻²], а также
знаковые вклады `ωz T`, `ωz S` в изменение `ωz²/2` [с⁻³]. Положительное значение
усиливает вращение независимо от знака ωz. Это **не** полная производная:
нет, в частности, члена `−ωz² div u`, бароклинного, вязкого и межфазного членов.
`buoy_h_enstrophy_s3` — скалярное произведение горизонтальной завихренности и
ротора плавучести. T использует **всю** горизонтальную завихренность, не только
бароклинную. Разность парных прогонов — чувствительность, а не маркировка источника.
`interface`: r≤84 м и z=90–240 м (фиксированное окно встречных потоков, не движущаяся
изоповерхность); `core`: r≤84 м и z=30–450 м; `ground`: r≤150 м и z<60 м. Окна
пересекаются. Средние взвешены объёмом и интегрированы по времени трапециями.

Оценка межмасштабной передачи: при гауссовой фильтрации в физических координатах
с нормировкой по объёмам внутри ящика `ũ=G(ρ₀u)/G(ρ₀)` и
`Pℓ=−[G(ρ₀uᵢuⱼ)−G(ρ₀)ũᵢũⱼ] ∂ⱼũᵢ` (сумма, Вт/м³). ℓ=20,40 м — стандартные
отклонения фильтра. Pℓ>0 соответствует прямой передаче. Это деформационный вклад,
не доказательство инерционного интервала или переноса из ствола именно в иглу.
Вблизи стенок возможны краевые эффекты фильтра. Pℓ не добавляется в RHS.

### Аудит энергии и кандидатов

`work_j` — интеграл мощности по воздуху, с весами обеих стадий. `air_drag` —
работа на воздухе, не суммарная потеря двух фаз; давление при D(ρ₀u)=0 может
совершать ненулевую работу. `visc_transport` — локальная работа вязкости плюс
локальная диссипация, в целом интеграл нулевой. Для двух наклонов скорости k₁ и k₂
дискретная разность энергии равна сумме работ плюс `dt²/8 ∫ρ₀ |k₂−k₁|² dV` на
каждом шаге (`rk_defect_j`). `relative_closure` — остаток этой идентичности,
нормированный на начальную кинетическую энергию; не погрешность прогноза.

`objects` хранит объекты по четырём порогам v15. Для каждого объекта ν и σ усреднены
по объёму; `Π=⟨σ⟩a²/⟨νeff⟩`, a — половина меньшей ширины PCA. Угол оценён по концам
центроидной линии относительно горизонтали. Распределения и средняя локальная мощность
считаются по парам объект–кадр, не по независимым событиям. Мощность внутри текущей
маски не равна изменению энергии движущейся маски. `away_and_resolved` — число таких
наблюдений вне примыкающего к стенке слоя и шириной не менее трёх максимальных
локальных шагов. Это минимальная отсечка, не тест сходимости.

При Q₀=0.001 с⁻² медиана Π для LES растёт 17.93 → 30.40 → 47.91, но первое
обнаружение сдвигается с 5.4 до 8.7 с. Все эти пары расположены у стенки,
медианный угол к горизонтали 1–2°. Ни на одном из четырёх порогов в десяти опытах
нет наблюдения, прошедшего оба фильтра качества. В окне встречных потоков наклонение
в среднем усиливает вертикальное вращение, но исключение контраста меняет этот вклад
примерно на 0.5% на двух сравнимых сетках. Вывод об устойчивом бароклинном рождении
вертикальных нитей по этим расчётам не подтверждён.

## v18 — горизонтальные иглы, вертикальные винты и заклёпки стенки

```bash
# Из корня репозитория
python3 tasks/tornado_master_equation_lab/scripts/run_wall_network.py
OPENBLAS_NUM_THREADS=1 python3 -m pytest tasks/tornado_master_equation_lab/tests/test_wall_network.py -q
```

`master_lab/wall_network.py` проверяет **структурную гипотезу**, а не установленный
закон распада торнадо. Ориентация игл здесь задана как кинематическое условие.
Это не поворот трубок Q из v17, не их идентификация как материальных вихрей
и не уравнение свободной поверхности. `cascade.py` по запросу возвращает также
давление, остальным клиентам возвращается исходный набор данных.

### Геометрия и события

* На каждом z находим R(z,t) по максимуму азимутального среднего скорости
  на радиусах 0–270 м с параболическим уточнением. Центр фиксирован. При двух
  максимумах R может перескочить между ними. 64 метки на слой — квадратура,
  **не число игл**. `dφ/dt=uθ(R,φ,z)/R`, высота неизменна, радиус следует за
  стенкой. Изменение азимута и радиуса — в горизонтальной плоскости. Вихревые
  дуги отбираются по `|ωθ|>0.02 с⁻¹` и `|ωθ|>|ωr|`; вертикальная компонента
  может присутствовать в том же месте. Число дуг меняется независимо от меток.
* Винт — кандидат в восходящий вращающийся канал на `0.8R`. Требуем w выше
  0.3 м/с и среднего по кольцу, `|ωz|>0.05 с⁻¹`, горизонтальный Qxy>0.001 с⁻².
  На следующем уровне по той же вертикали проверяются подъём, Qxy и совпадение
  знака ωz. `Qxy=−tr((∇xy uxy)²)/2`. Это разрешённая часть вращения, которая
  может включать главный ствол; не доказательство отдельных винтовых осей.
* Заклёпка — кандидат на стенке, не заранее расставленный узел. В одной точке
  нужны игла, соседний винт, локальное вертикальное вращение на R (Qxy>0 и
  |ωz|>0.05 с⁻¹), смещение от среднего поворота уровня >0.005 рад, логарифм
  растяжения дуги относительно среднего расширения >0.01 и изменение местной
  аномалии давления любого знака быстрее 0.01 P₀/с. Растяжение оценивается по
  отношению углового зазора между соседями к исходному. Это замена напряжения,
  а не расчёт упругой силы. Совпадение условий не устанавливает причинность.
* Диагностика использует динамическое давление проекции v17 текущего состояния
  **до** дополнительной силы v18. Аномалия = давление метки минус среднее
  давление стенки этого уровня. `P₀=max(10 Па,|p̄(R,0)−p(0,0)|)` для каждого z.
  Локальный зазор `g=|p(R,φ,z)−p(0.8R,φ,z)|/P₀` не зависит от выбора нуля
  давления. На заклёпке при g>0.20 сохраняется память нагрузки на 2 с; новое
  событие продлевает её. Перекрут — модуль разности накопленных углов парных
  меток, стартовавших на одном азимуте примерно в 60 м друг от друга по высоте,
  в оборотах. Не полный поворот воронки и не наклон иглы.
* Локальная **дополнительная** диффузия требует одновременно памяти нагрузки,
  перекрута ≥0.25 оборота и g≤0.10 на той же метке. Вариант `sensitive` — 0.125
  оборота. Поиск распада независим: модуль дефицита давления и скорость на
  40–200 м должны оба удерживаться ниже 20% начальных не менее секунды.
  Никакого обнуления скоростей при совпадении давлений. Это проверяемые пороги,
  не калибровка по наблюдениям. Базовая LES и молекулярная диффузия остаются.

### Связь с движением и энергией

Маски интерполируются периодически по азимуту и с гауссовым радиальным весом
σ=15 м. На пересечении дуги и канала поворот `(duθ,dw)=k(−w,uθ)` при
`k=0.10 |ωz| f_z` переориентирует импульс без собственной работы. Из блока
`tasks/tornado_assembly/scripts/b_water.py` взято `f_z=[1−(0.75−b)²]/2`,
`b=1/(4π+2√3)`; в `no_b` только здесь b=0. Это новая гипотеза использования
веса, а не измеренный коэффициент. Отдельно `no_screw` выключает поворот, не
удаляет фоновую закрутку или обмен с частицами. На маске заклёпки торможение
`−0.005 |u_h| u / (15 м)` не добавляет энергии. На совпавших метках тензор
добавочной диффузии импульса `diag(1.5,1.5,6) м²/с` диссипативен благодаря
сопряжённой дивергенции v17. Нет дополнительной тепловой подпитки. Три силы
совместно проецируются на Dm=0, работа корректирующего давления учтена отдельно.
Восходящий массовый поток — интеграл положительной части потока через грань
на четверти индекса высоты; физическая высота указана в `flux_height_m`. Знаковый
поток через полную плоскость в закрытой области нулевой. Изменение R вызывается
новым полем скорости, не задано законом сужения. Время: SSP-RK2 с замороженными
масками на обеих стадиях, явный шаг меток и памяти. Не заявляется второй порядок
для событий или сходимость моментов появления заклёпок.

`results/wall_network.json`: значения через 0.3 с; `site_samples` суммирует
метки по шагам интегратора, не уникальные вихри. В основном сценарии `markers`
хранит азимуты и битовые флаги: 1 — горизонтальная дуга, 2 — канал,
4/8 — заклёпка с ростом/падением давления, 16 — согласованное перемешивание.
`results/wall_network.html` показывает геометрию основного опыта за первые 24 с
через 0.6 с. Вращение вида не меняет поля. Длинные штрихи или соседние отметки
могут относиться к одной и той же области. Исходная конфигурация v17 36²×24,
шаг 0.05 с, без засева; дополнительные проверки на 48²×32 и при половинном шаге.

### Проверка гипотезы об окончании вихря

Сравнены десять прогонов, включая две 48-секундные траектории с разрешённой и
выключенной дополнительной диффузией. В длинном опыте максимальный перекрут
на 48 с — 0.621 оборота. Средний перепад стенка минус центр на 40–200 м
уменьшился с 456.82 до 3.37 Па, но из-за смены знака на разных высотах
`mean_abs_deficit_pa` составляет 12.28 Па. Скорость вращения снизилась с
22.12 до 7.75 м/с. Одновременного локального выполнения условий не было,
`work_j.mixing=0`, контроль без добавочной диффузии совпал с основным.
Не следует приписывать наблюдаемое ослабление срабатыванию этой гипотезы.
Тем более это не проверка механизма окончания реального торнадо. В длинном
опыте метки местами сближаются намного сильнее пространственного разрешения
сетки. Переключение между максимумами R и закрытость ящика ограничивают выводы.

### v18 — English summary

Horizontal wall markers move at fixed height. Azimuthal vorticity selects arcs;
rotating updrafts inside the wall indicate possible vertical screws. A rivet
candidate additionally requires wall rotation, relative displacement, stretching
and a pressure change of either sign. These are local tests, not counts of
independent vortices. The screw redirects momentum; rivet drag removes energy.
Additional anisotropic mixing requires recent loading, differential rotation of
at least a quarter turn and a small wall-to-channel pressure gap at the same
marker. The thresholds are exploratory. Projection pressure is not absolute
thermodynamic pressure. The signed wall-to-centre deficit can cancel across
heights, so both signed and absolute averages are reported. No mixing event or
collapse was detected in ten runs. The two 48 s histories agree with and without
extra mixing; weakening alone does not support the proposed trigger. Use the
commands above to regenerate the JSON protocol and standalone HTML viewer.

## Master v19 — связность стенки и возврат энергии встречных течений

Из `tasks/tornado_master_equation_lab` / from this directory:

```bash
python3 scripts/run_collective.py  # network, natural, regional; либо имя одного опыта
python3 scripts/run_sky.py         # 10 независимых сравнений
python3 scripts/view19.py          # standalone results/collective19.html
OPENBLAS_NUM_THREADS=1 python3 -m pytest tests/test_collective.py -q
```

### 19.1–19.8. Стенка

`master_lab/connectivity.py` подключается к интегратору v18. Три опыта по 48 с,
36²×24, dt=0.05 с, вывод через 0.3 с: `results/{network,natural,regional}19.json`.
`natural` отключает дополнительные силы v18, но оставляет LES, частицы, трение
и диагностические метки. Это контроль затухания, не атмосфера без диссипации.

* Для S=(∇u+∇uᵀ)/2 измеряем положительную часть eθᵀSeθ на R и Szz на 0.8R.
  `horizontal_s`, `vertical_s` — средние по соответствующим маскам, с⁻¹, при
  пустой маске 0. Это скорость растяжения, не механическое напряжение.
* Для каждого из 64 равномерных азимутов берём ближайшую подвижную метку уровня.
  Граф двухслойный: горизонтальные рёбра по дугам (периодично), вертикальные
  по винтам (без замыкания сверху вниз). Связь слоёв — только через заклёпку
  или её память нагрузки. `rows` — шестнадцатеричные биты 1/2/4/8 для дуги,
  винта, связи/памяти, малого зазора. Узлы не равны числу вихрей. Интерполяция
  разреженных меток и переходы между пиками R могут резко менять связность.
* Отдельно строятся четырёхсвязные пятна g≤0.10 на развёртке между крайними
  уровнями (22×64). Доли ячеек не равны физической площади. g — нормированный
  модуль разности давлений проекции на R и 0.8R, не перепад стенка–центр.
* `network` сохраняет порог v18. `regional` дополнительно разрешает запуск
  на нагруженном узле с |перекрутом|≥0.25 оборота, если среднее g по узлам его
  связной компоненты ≤0.10. Нужны оба слоя и ≥4 узлов; пересечения учитывают
  обе вершины. Это альтернативная область усреднения, а не уменьшение порога.
  В обоих случаях действует память 2 с после нагрузки при g>0.20. `mix_sites`
  относится к локальному правилу, `regional_nodes` — к групповому. На графе
  от источника со значением 1 интенсивность релаксирует к среднему нагруженных
  соседей за 1 с, без нагрузки обнуляется. Это маска для диссипативной силы
  v18, а не перенос самой энергии между вершинами. `spread_cells` исключает
  источники. Работоспособность распространения проверена на синтетическом графе.
* В 12 с крупнейшая компонента включает 1024/1854 узлов, в 18 с — 112/1768.
  Пик пятна малого зазора 832/1408 в 46.2 с; контроль 902/1408 в 42.6 с.
  Максимальное относительное падение скорости между кадрами через 1.2 с
  (4 интервала) 4.25% против 5.07% в контроле. На 48 с скорость 7.75 против
  7.01 м/с, средний модуль перепада стенка–центр 12.28 против 19.91 Па.
  Два опыта с обратной связью совпадают по общим полям. Работа добавочной
  диффузии нулевая. Ни признаков запуска каскада, ни распада по критерию v18.
  Критического угла из этих данных определить нельзя.

### Верхний слой: отдельный эксперимент `master_lab/sky.py`

`results/sky19.json`: 18 с, закрытый ящик 600×600×480 м, ρ=1 кг/м³, SSP-RK2,
центральная адвекция, проекция, молекулярная вязкость и Смагоринский v17.
Нет готового ствола, облачной термодинамики, частиц, внешнего притока и кориолисовой
силы. Начальные гауссовы струи ±24 м/с из x=∓108 м, z=335 м, y=∓offset,
ширины σ=(68,62,49) м, с последующей проекцией. Смещение задаёт начальный
угловой момент. Это не моделирование целой грозы или наблюдаемого спуска.

Проверяется **один вариант** гипотезы о Б, не закон высвобождения энергии.
Пусть b=1/(4π+2√3), θ=asin(b), G=1[z≥240 м] clip(−div_h u / (0.1 с⁻¹),0,1).
Из локальной SGS-потери ε (Вт/м³) выделяем бюджет B=b G ε. До проекции
добавляем плотность силы `F=B R(ω,θ)u / (|u|² + (1 м/с)²)`. Ось — местная
завихренность, при нулевой оси поворота нет. Норма R u равна норме u, поэтому
`u·F ≤ B`. Проекция при постоянной плотности не меняет интегральную работу на
бездивергентном поле. `returned_j` уже входит в уравнение движения с плюсом,
`loss_j` включает всю SGS-потерю, `budget_j` не добавляется второй раз.
Это мгновенный частичный возврат, **не** измеренный обратный каскад, не запас
энергии облака и не доказательство выделенности θ. Не наложено отдельного
условия нулевого момента дополнительной силы. Проверяется энергетический баланс
с поправкой SSP-RK2, а не сохранение углового момента в замкнутой коробке.

Γ(z) — сумма ωz dA по центрам ячеек в диске r≤90 м. `unsigned` интегрирует |ωz|.
`high` и `low` — простые средние по уровням z≥240 и z<120 м. Диск фиксирован,
не отслеживает смещённые вихри. Различия дискретизации диска и уровней также
влияют на сравнение сеток. При offset=30 м Γ сверху растёт 775.52→1413.77 м²/с,
снизу в конце 0.0296. Из 11.090 МДж SGS в бюджет попало 422.51 кДж, возвращено
394.96 кДж. На 28²×20, dt=0.1 с, без возврата Γ=1413.16, с возвратом без поворота
1413.72, с обратным углом 1413.66; dt=0.05 с даёт 1413.77 с Б. При 36²×24 с/без
возврата 1616.10/1615.52. Разница сеток превосходит эффект Б. При offset=0
суммарная Γ близка к нулю с Б и без неё; зеркальное смещение меняет знак.

### English summary

The two experiments are independent. Wall strands are linked by active or recently
loaded rivets. Directional strain rates are kinematic proxies, not stresses.
A large patch of small pressure gaps is not the same as a loaded, twisted component.
Neither local nor component-averaged thresholds triggered mixing; natural decay
also produced large patches. Graph fragmentation did not establish sudden collapse.
The upper-jet experiment redirects a bounded fraction of instantaneous SGS loss
around local vorticity using Rodrigues' formula. Rotation alone supplies no energy.
Offset jets already carry angular momentum. Reversing the offset reversed the
circulation; head-on symmetry gave near-zero net circulation. Grid effects dominate
the angle effect. This shallow closed box cannot establish storm-scale tornadogenesis,
a preferred angle, or descent from cloud to ground. See the commands above to reproduce.
