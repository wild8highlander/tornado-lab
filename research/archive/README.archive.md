> **ARCHIVED SNAPSHOT (2026-12-21).** Historical description of the original
> `phi-gyre-research-bundle.zip`. In this repository the bundle is unpacked:
> `bundle/` holds the archived research copy 1:1, the archived laboratory
> snapshot lives in `../../legacy/lab-snapshot/`, and the current components
> are `../` (research) and `../../lab/`.

# φ-Gyre Research Bundle — laboratory and independent research

Этот ZIP содержит **только** локальный исследовательский слой:

- `research/` — независимый point-vortex код, тесты, audit и не-монографические
  JSON/CSV-результаты;
- `tornado-lab/` — спектральный Python/API/web-прототип, тесты и
  `data/validation/` с аналитическими JSON/CSV-артефактами;
- `README.md`, `MANIFEST.json` и `SHA256SUMS.txt`.

## Явно исключённый scope

В архиве **нет** `source/` и staged upstream tree, нет всех каталогов
`monograph/`, нет φ-DOCX/PDF/LaTeX, текстовых монографических извлечений,
`full_repo` и остальных staged файлов. Upstream L17 tally и prototype smoke не
считаются независимой физической валидацией. Точный перечень и SHA-256 каждого
включённого файла находятся в `MANIFEST.json` и `SHA256SUMS.txt`.

## Статус физики

Point-vortex расчёты воспроизводимы как арифметика/траектории своей модели, но
не являются DNS- или торнадо-валидацией. В лаборатории впервые добавлены
отдельные numerical checks: точное плоское Taylor–Green, genuine 3D
ABC/Beltrami и независимый Lamb–Oseen радиальный diffusion benchmark.
φ/gyre-теория остаётся гипотезой/point-vortex моделью и развивается отдельно
от DNS-эталонов. Это не прогноз реального торнадо.

Подробности point-vortex findings и limitations: `research/RESEARCH_REPORT.md`.
Команды валидации и формулы: `tornado-lab/README.md`.

## Быстрый старт

Требуется Python 3.10+ и NumPy.

```bash
# из корня распакованного архива
python research/run_audit.py --no-upstream
cd research && python -m unittest -v test_phi_model.py
cd ../tornado-lab && python -m unittest discover -s tests -v
python validation.py --output data/validation
```

`run_audit.py` не импортирует и не запускает upstream L17. Если optional
upstream JSON отсутствует (как в этом archive scope), comparison помечается
`available: false`; локальные расчёты всё равно выполняются.

Запуск веб-прототипа:

```bash
cd tornado-lab
python app.py --host 0.0.0.0 --port 8000
```

Откройте live preview от Arena или `http://localhost:8000` локально. CLI и API
поддерживают export CSV/JSON; команды examples находятся в
`tornado-lab/README.md`.

## Контроль целостности

```bash
sha256sum -c SHA256SUMS.txt
python - <<'PY'
import json
m = json.load(open('MANIFEST.json'))
print(m['file_count'], m['total_bytes'])
print(m['scope'])
PY
```

ZIP packager additionally verifies CRC, every payload hash and the absence of
forbidden monograph/DOCX/PDF/LaTeX paths before writing `archive_report.json`.


## Contents of this archive directory (as unpacked in the repository)

- `bundle/` — the archived `research/` copy 1:1 (older `phi_model.py`,
  `run_audit.py`, tests, and `results/` matching `RESEARCH_REPORT.md`);
- `RESEARCH_REPORT.md` — independent point-vortex audit report (archived
  snapshot, with a header notice);
- `archive_report.json` — build scope and file list of the original ZIP;
- `build_archive.py` — the packaging script that produced the ZIP;
- `download_report.json` — one-off source-download log from
  `navier-stokes-b` recorded during the bundle build.

The archived laboratory half of the bundle is preserved in
`../../legacy/lab-snapshot/`.
