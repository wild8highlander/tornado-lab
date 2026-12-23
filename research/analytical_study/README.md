# Tornado Lab — Полное аналитическое исследование (разделы 2.7 + 2.8)

Готовый исследовательский пакет, дополняющий репозиторий `tornado-lab` точными аналитическими следствиями, численным моделированием вихревых вспышек (vortex breakdown) и отдельным разбором идей **винтов**, **заклёпок** и **утолщения ствола**.

## Состав пакета

- `REPORT.md` — полный научный отчёт на русском языке со всеми выводами, таблицами и честными ограничениями (разделы 1–6).
- `REPORT_DEEP_ADDENDUM.md` — углублённое приложение: мост Лэмб–Озеен ↔ Бюргерс–Ротт, динамическая вспышка из ОДУ Бюргерса–Ротта, ненормальная связь мод $(m=0, m=2)$.
- `SCREW_THREAD_THEORY.md` — продвинутая теория резьбы: геометрия Френе–Серре, точный закон сохранения длины стали, 3D-проектор сопротивления, брэгговский синхронизм, замкнутый оптимум $\beta^*$.
- `B_CORRECTION_THEORY.md` — аналитика поправки $b = 1/(4\pi + 2\sqrt{3})$: три узла фиксации (резьба мультипликативно/аддитивно, затухание $\gamma(1\pm b)$).
- `research/full_analysis.py` — воспроизводимый Python-скрипт расчётов (проверяет сертификат `CERTIFIED_GAMMA`, мультиполи $C_{n_\theta}$, тензоры спирали `screwLayout`, пороги мод 2.8 и ОДУ вихревых вспышек).
- `research/generate_plots.py` — генерация графиков 01–05 высокого разрешения (после `full_analysis.py`).
- `research/deep_analysis.py` — расчёты приложения DEEP (мост Бюргерса–Ротта, динамические вспышки, ненормальная матрица мод).
- `research/screw_thread_analysis.py` — расчёты теории резьбы (Френе–Серре, сохранение длины, оптимум $J(\beta)$) и график 06.
- `research/b_correction_analysis.py` — расчёты поправки $b$ и график 07.
- `data/analytical_study_results.json` — все численные результаты основного отчёта в JSON (иммутабельный протокол).
- `data/deep_analysis_results.json`, `data/screw_thread_advanced.json`, `data/b_correction_results.json` — протоколы трёх углублённых разделов.
- `plots/` — 7 иллюстраций:
  1. `01_scale_invariance_and_kelvin.png` — спектр Кельвина и добротность $Q_1 \approx 936{,}9$
  2. `02_symmetry_harmonics_golden_step.png` — подавление мультиполей золотым шагом `458/1200`
  3. `03_screw_helix_tradeoff.png` — закон сохранения следа винта и оптимум хиральности $\chi$
  4. `04_rivets_modal_thresholds.png` — сценарии мод 2.8 и порог устойчивости `ringToM2` vs $d_2$
  5. `05_vortex_breakdown_flare.png` — динамика вихревых вспышек и бокового ухода ствола
  6. `06_screw_thread_advanced.png` — геометрия резьбы, синхронизм и оптимум $\beta^*$
  7. `07_b_correction_sensitivity.png` — чувствительность резьбы и затухания к поправке $b$
- `ts_patches/analytical_invariants.selftest.ts` — самотест инвариантов для `app/src/physics/` (рабочая копия уже установлена в `app/src/physics/analytical_invariants.selftest.ts` и входит в `npm run selftest`; файл в `ts_patches/` сохранён как запись исходной поставки).
- `SHA256SUMS.txt` — хэши всех файлов пакета.

## Воспроизведение расчётов

```bash
python3 research/full_analysis.py
python3 research/generate_plots.py
python3 research/deep_analysis.py
python3 research/screw_thread_analysis.py
python3 research/b_correction_analysis.py
```

Каждый скрипт перезаписывает свои файлы в `data/` и `plots/`. Контрольная проверка 2026-12-23: все четыре JSON-протокола воспроизводятся побайтово по значениям (0 расхождений при допуске 1e-12), графики — с точностью до метки времени PNG (±1 байт).

Требования: Python 3.10+, `numpy`, `scipy`, `matplotlib`.

## Интеграция в репозиторий (2026-12-23)

Пакет включён в репозиторий как аналитическое приложение к разделам
2.7–2.8 (см. раздел 2.11 в [`lab/overview.md`](../../lab/overview.md)):

- рабочая копия самотеста установлена в
  [`app/src/physics/analytical_invariants.selftest.ts`](../../app/src/physics/analytical_invariants.selftest.ts)
  и добавлена в цепочку `npm run selftest`;
- численные протоколы `data/*.json` закоммичены как иммутабельные записи;
- скрипты `research/*.py` воспроизводят протоколы без изменений.

## Провенанс

Пакет получен как архив `tornado_lab_analytical_study_v4.zip`
(SHA-256 `0c561da38746cf53848b6fa8ce25d5a9f745ac3b5dd05a114ee9fdd238b0f2b6`)
и включён в репозиторий без изменений содержимого; единственные правки
относительно исходной поставки — этот README (уточнён состав и добавлены
разделы интеграции/провенанса) и `SHA256SUMS.txt`. Хэши всех остальных
файлов соответствуют исходному архиву.
