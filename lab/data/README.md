# Протоколы и эталонные поля (`lab/data/`)

Файлы в этой папке — закоммиченные численные протоколы и эталонные поля,
создаваемые скриптами проекта. Имена файлов-протоколов неизменяемы: это
экспериментальные записи, воспроизводимые закоммиченными скриптами `lab/`.
Все Boussinesq/LES-параметры безразмерные и заданы внутри репозитория; это
не наблюдения конкретного торнадо.

## Ядро и валидация

- `stage5_validation.json`, `stage5_validation2.json`,
  `stage5_validation2_radial.json` — контролируемые валидационные протоколы
  (см. `docs/VERIFICATION.md`, главы 3–5); воспроизводятся
  `run_validation.py` и `run_validation2.py`.
- `stage4_atmospheric_64_fields.npz`, `stage5_atmospheric_48_fields.npz` —
  эталонные поля атмосферной ветки (`run_atmospheric_studies.py`,
  `run_dynamics_studies.py`).
- `acoustic_n*.json`, `couette_n*.json` — параметры валидационной кампании II.
- `boussinesq_reference_fields.npz`, `les_fields.npz`,
  `compressible_stage3_fields.npz` — эталонные поля веток.

## Сопряжение с наблюдениями

- `stage6_unified_moore.json` — унифицированный случай Мура-2013
  (`run_unified_moore.py`).
- `stage6_unified_radar_pairs.json` — пер-парный протокол сопоставимости
  радар/модель.
- `stage6_unified_invariants.json` — таблица инвариантов веток.
- `stage6_r2_seed.json` — протокол шторм-относительного фрейма и
  радарно-ограниченного сида (`run_r2_r3.py`).
- `stage6_r2_moore_moist_fields.npz` — влажный фон связанного случая.
- `stage6_r4_sensitivity.json` — конвейер чувствительности R4
  (`run_r4_harness.py`).

## Расширения (2.1–2.11)

- `stage7_full_functions.json/.npz` — 2.1, матричные операторы + полные
  функции (`run_full_functions.py`).
- `stage8_lattice.json` — 2.2, решёточная матрица (`run_lattice.py`).
- `stage8_needle_ensemble.json` — 2.3a, смешанный игольный ансамбль
  (`run_needle_ensemble.py`).
- `stage9_needles.json/.npz`, `stage9_needle_ladder.json/.npz` — 2.3b,
  антенная решётка и лестница апертур (`run_needles.py`).
- `stage9_needle_derivation.json/.npz` — 2.3c, аналитический вывод констант
  (`run_needle_derivation.py`).
- `stage9_preflight.json` — 2.4, preflight атмосферной связи
  (`run_needle_coupling.py`).
- `stage10_benchmark.json` — 2.5, лаборатория дискретизации
  (`python -m vortex_grid_lab`).
- `stage11_tornado_state.json` — 2.6, конструктор торнадо
  (`run_tornado_state.py`).
- `stage9_pi_antenna.json` — 2.7, Π-иглы-стабилизатор (`run_pi_needles.py`).
- `stage11_vortex_core.json`, `stage11_vortex_core_sweep.json` — 2.8,
  устойчивость ядра вихря (`run_vortex_core.py`).

Наличие временной устойчивости или малого `div(u)` не является
доказательством пространственной сходимости или физической валидации
торнадо.
