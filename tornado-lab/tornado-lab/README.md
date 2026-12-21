# PHI·GYRE — исследовательская лаборатория

Это компактный спектральный прототип несжимаемых уравнений Навье–Стокса с
диагностикой и независимыми аналитическими проверками. Он предназначен для
проверки численной схемы и invariants/diagnostics **до** развития отдельной
φ/gyre-гипотезы. Это не валидированный DNS торнадо, не прогноз реального
торнадо и не доказательство регулярности.

Новый архивный scope исключает монографические каталоги и φ-DOCX/PDF/LaTeX.
Лаборатория, `research/` и не-монографические результаты сохраняются отдельно.

## Быстрый запуск

Требуется Python 3.10+ и NumPy. Веб-интерфейс не использует CDN, React или
другие внешние UI-зависимости.

```bash
cd tornado-lab
python -m pip install -r requirements.txt
python app.py --host 0.0.0.0 --port 8000
```

Откройте live preview от Arena или `http://localhost:8000` локально.

В браузере можно выбрать:

- `φ-seed` — reduced 3D-начальное поле с циркуляциями `13, 13, 21, 21` и
  `R1/R2 = φ`;
- `Taylor–Green` — точное плоское решение, вложенное в периодический 3D-бокс;
- `ABC/Beltrami` — genuine 3D Beltrami-эталон.

Для аналитических режимов интерфейс автоматически выбирает `control` без
Кориолиса и без гиревого кика. Lamb–Oseen является отдельным радиальным
проверочным расчётом и запускается через `validation.py`, а не через
периодический 3D seed.

## Уравнения и численная схема

На периодическом боксе `[0, 2π]³` решается

```text
∂u/∂t + (u·∇)u = -∇p + νΔu + Coriolis,
div u = 0,       ν = 1/Re.

В роторной форме, после поглощения градиента в давления:

P[(u·∇)u] = P[-u × ω],       ω = curl u.
```

Знак минус здесь существенен. Численная схема:

- псевдоспектральное представление по FFT;
- сетки `8³`, `16³`, `24³`, `32³`;
- 2/3-деалиасинг;
- проекция Лера после нелинейных операций;
- интегрирование Хёна (RK2), `dt` по умолчанию `0.025`;
- необязательный член Кориолиса `f = 1/Ro`;
- отдельный геометрический оператор φ/gyre, который не используется в
  аналитических валидационных прогонах.

## Аналитические эталоны

### 1. Taylor–Green

Для плоского решения с `F(t) = exp(-2νt)`:

```text
u = cos(x) sin(y) F,   v = -sin(x) cos(y) F,   w = 0.
```

Поле не зависит от `z` и вложено в 3D-бокс. Это проверяет инвариантное
плоское подпространство спектрального решателя. **General 3D Taylor–Green не
используется как closed-form exact solution**: для общего 3D начального поля
такого замкнутого решения не предполагается.

### 2. ABC/Beltrami — genuine 3D

Для

```text
u = (A sin z + C cos y,
     B sin x + A cos z,
     C sin y + B cos x)
```

при `A=1`, `B=0.7`, `C=0.4` выполняются `curl u = u`, `Δu = -u`, а
нелинейный член является градиентом `|u|²/2`. Точное вязкое решение имеет вид
`u(t) = exp(-νt) u(0)` с соответствующим давлением. Это отдельный подлинно
трёхмерный benchmark, не плоская Taylor–Green-подстановка.

### 3. Lamb–Oseen — отдельный радиальный диффузионный эталон

Для азимутальной скорости и осевой завихрённости:

```text
uθ(r,t) = Γ/(2πr) [1 - exp(-r²/(4νt))],
ωz(r,t) = Γ/(4πνt) exp(-r²/(4νt)).
```

Независимый Crank–Nicolson-решатель решает радиальное уравнение тепла для
`ωz`; азимутальная скорость восстанавливается интегрированием завихрённости.
В расчёте нет адвекции, Кориолиса, φ-seed или gyre-оператора. Конечная радиальная
граница `Rmax=8` используется при параметрах, где её влияние пренебрежимо мало;
ограничение явно записано в JSON.

## Воспроизводимая валидация

Запустите все проверки и сохраните JSON/CSV:

```bash
cd tornado-lab
python validation.py --output data/validation \
  --grid 16 --re 20 --dt 0.02 --steps 25 --lamb-grid 512
```

Создаются:

- `data/validation/validation_results.json` — параметры, точные значения и ошибки;
- `data/validation/summary.json` — короткая сводка;
- `data/validation/taylor_green_history.csv` и `taylor_green_validation.csv`;
- `data/validation/abc_history.csv` и `abc_validation.csv`;
- `data/validation/lamb_oseen_profile.csv` — численный и точный радиальные профили;
- `data/validation/lamb_oseen_convergence.json` — refinement runs `64/128/256/512`.

Для спектральных эталонов сравниваются energy, enstrophy и поле скорости с
точным решением. Для Lamb–Oseen измеряются относительные `L2`-ошибки
завихрённости и скорости и наблюдаемый порядок сходимости. Эти проверки
подтверждают численную реализацию соответствующих уравнений; они не
валидируют φ/gyre-модель или атмосферу.

Отдельный спектральный прогон можно запустить через CLI:

```bash
python run_experiment.py --grid 16 --re 20 --steps 25 \
  --mode control --no-rotation --initial-condition taylor_green \
  --no-normalize-energy --output data/taylor_green.json
```

## Метрики и API

Основные метрики: `energy`, `enstrophy`, `vorticity_max`, `bkm_integral`,
`dissipation`, `divergence_max` и измеренное изменение энергии при gyre-киках.
Для аналитических режимов API дополнительно возвращает:

```text
validation.current.decay_factor
validation.current.exact_energy
validation.current.exact_enstrophy
validation.current.energy_rel_error
validation.current.enstrophy_rel_error
validation.current.velocity_l2_rel_error
validation.current.velocity_max_abs_error
validation.history
```

HTTP endpoints остаются same-origin:

| Метод | Путь | Назначение |
|---|---|---|
| GET | `/api/health` | работоспособность |
| GET | `/api/state` | конфигурация, метрики, поле, трассеры и validation |
| POST | `/api/reset` | сброс с JSON-конфигурацией |
| POST | `/api/step` | `{ "steps": 1 }` |
| POST | `/api/run` | сброс + пакетный прогон |
| GET | `/api/export.csv` | история метрик |
| GET | `/api/export.json` | история, конфигурация и validation |

## Тесты

```bash
python -m unittest discover -s tests -v
```

Набор проверяет геометрию φ-seed, дивергентность, конечность RK2/gyre-шагов,
CSV/JSON export, точные Taylor–Green и ABC решения, запрет forcing/gyre в
эталонных режимах и сходимость Lamb–Oseen. Это unit/regression tests, а не
независимая физическая валидация торнадо.

## Ограничения и следующий шаг

- φ-seed — reduced 3D-параметризация, а не решение уравнений точечно-вихровой
  модели; φ/gyre остаётся гипотезой/point-vortex моделью до отдельной проверки.
- Периодический бокс не заменяет атмосферу: нет рельефа, стратификации,
  плавучести, облаков и граничных слоёв.
- Низкое разрешение не разрешает тонкую структуру вихря; короткие прогоны не
  являются DNS-валидацией.
- Проекция после gyre-поворота может менять энергию; это явно измеряется.
- Следующий этап — invariants/diagnostics и validation; отдельная φ/gyre-теория
  развивается после этого и не смешивается с DNS-эталонами.

## Структура

```text
tornado-lab/
├── app.py                 # standard-library HTTP server + API
├── solver.py              # spectral NS core, seeds, diagnostics, validation state
├── validation.py          # TG/ABC + independent Lamb–Oseen validation CLI
├── run_experiment.py      # CLI experiments and control/gyre comparison
├── static/                # dependency-free browser interface
├── tests/test_solver.py   # 10 regression/validation tests
├── data/validation/       # reproducible JSON/CSV validation artifacts
└── requirements.txt
```
