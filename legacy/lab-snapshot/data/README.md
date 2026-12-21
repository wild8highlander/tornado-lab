# Результаты лаборатории

`validation/` содержит воспроизводимые результаты `validation.py`:
спектральные Taylor–Green и ABC/Beltrami-прогоны, отдельный Lamb–Oseen
радиальный расчёт и его grid-convergence. JSON/CSV можно regenerated командой:

```bash
cd tornado-lab
python validation.py --output data/validation
```

Другие JSON/CSV здесь создаёт `run_experiment.py`. Генерируемые прогоны — это
диагностические artifacts, а не валидированный прогноз торнадо. Кэш
`__pycache__` и временные `validation_test` в архив не включаются.
