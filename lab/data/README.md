# Протоколы и эталонные поля (`lab/data/`)

Файлы в этой папке — закоммиченные численные протоколы и эталонные поля,
создаваемые единой задачей-ансамблем `ensemble` в `lab/pipeline.py`. Имена
файлов-протоколов неизменяемы: это экспериментальные записи, воспроизводимые
одной командой `python -m lab.pipeline` (или точечно —
`python -m lab.pipeline --only БЛОК`; полный список блоков — `--list`).
Все Boussinesq/LES-параметры безразмерные
и заданы внутри репозитория; это не наблюдения конкретного торнадо.

Сводный артефакт `unified_results.json` — результат последнего прогона
задачи-ансамбля: профиль, статус, время и headline-метрики всех блоков
вместе.
`_fast/` — smoke-профиль (в .gitignore, протоколы не заменяет).

## Ядро и валидация

- `experiment.json` / `experiment.csv` / `experiment_baseline.csv` — задача
  `gyre_experiment`: спектральная ветка, гиря против контроля.
- `stage5_validation.json` — задача `validation1`: акустический импульс,
  пристеночный Куэтт, радиальный сид.
- `stage5_validation2.json` — задача `validation2`; `acoustic_n*.json`,
  `couette_n*.json`, `stage5_validation2_radial.json` — кэши её per-case
  результатов (прерванный свип продолжается с кэша).
- `stage4_studies.json`, `stage4_atmospheric_64_fields.npz` — задача
  `atmospheric_studies`: эталонные поля атмосферной ветки.
- `stage5_studies.json`, `stage5_atmospheric_48_fields.npz` — задача
  `dynamics_studies`: границы, ghost-check, прогон на 48³.
- `boussinesq_reference_fields.npz`, `les_fields.npz`,
  `compressible_stage3_fields.npz` — эталонные поля веток (записаны CLI
  модулей `boussinesq.py` / `compressible.py`).
- `boussinesq_sensitivity.json` (+ CSV), `les_studies.json` (+ CSV),
  `compressible_stage3_studies.json` (+ CSV) — задачи `boussinesq_studies`,
  `les_studies`, `compressible_studies`.

## Сопряжение с наблюдениями

- `stage6_unified_invariants.json`, `stage6_unified_moore.json` (+ NPZ полей),
  `stage6_unified_radar_pairs.json` — задача `unified_moore` (R1).
- `stage6_r2_seed.json`, `stage6_r2_moore_moist_fields.npz` — задача
  `r2_r3` (R2); её R3-часть пишет `empirical/data/curated/`
  (`stage6_r3_comparison.json`, `comparison_manifest.json`).
- `stage6_r4_sensitivity.json` (+ кэш `stage6_r4_cache/`) — задача
  `r4_harness` (R4).
- `stage7_full_functions.json/.npz` — задача `full_functions`: 2.1, полные
  производные функции на снимке связанного случая.
- `stage12_radial_fit.json` — блок `radial_fit`: обобщённый профиль по
  Doppler-снимку, циклострофическое Δp, конденсационное замыкание R_funnel,
  сравнение с EF-каталогом SPC (ρ ≈ 0.494, n = 71352).

## Решётка и игольные модели

- `stage8_lattice.json` — задача `lattice`: 2.2, решёточная матрица
  (directional check 5.7e-8).
- `stage8_needle_ensemble.json` — задача `needle_ensemble`: 2.3a.
- `stage9_needles.json/.npz`, `stage9_needle_ladder.json/.npz` — задача
  `needles`: 2.3b, антенная решётка и лестница апертур. Антенная матрица
  считается там, где сборка решётки помещается в память машины; иначе
  в протоколе остаётся честная причина пропуска.
- `stage9_needle_derivation.json/.npz` — задача `needle_derivation`: 2.3c,
  аналитический вывод констант тора.
- `stage9_atmospheric_needle_comparison.json` — задача `needle_coupling`: 2.4.
- `stage9_preflight.json` — коммит-запись preflight атмосферной связи
  (историческая, задачей 2.4 не перезаписывается).
- `stage9_pi_antenna.json` (+ отчёт-md в .gitignore) — задача `pi_needles`:
  2.7, Π-иглы.
- `stage10_benchmark.json` — задача `grid_lab`: 2.5, лаборатория
  дискретизации.

## Конструктор торнадо и устойчивость

- `stage11_tornado_state.json` — задача `tornado_state`: 2.6, конструктор
  торнадо.
- `stage11_vortex_core.json`, `stage11_vortex_core_sweep.json` — задача
  `vortex_core`: 2.8, устойчивость ядра.
- `stage2_lattice_eigen.json` — задача `lattice_eigen`: 2.10, спектр
  линеаризованных Эйлера на решётке (включая рефайнмент 12³).

Наличие временной устойчивости или малого `div(u)` не является
доказательством пространственной сходимости или физической валидации
торнадо.
