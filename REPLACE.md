# Как заменить репозиторий этим архивом (REPLACE.md)

Этот архив — **полное дерево репозитория tornado-lab** после реструктуризации.
Он заменяет весь репозиторий целиком: история git сохранена, все изменения
проиндексированы, остаётся только закоммитить и запушить.

## Что изменилось в этой версии

1. **`lab/` — один код с одной задачей.** `lab/master_equation.py` объединяет
   прежние `master_equation.py` + `two_cylinder.py`: штопорные тождества,
   сборка оператора, проверка букв и запись обоих якорных протоколов
   (`two_cylinder_corkscrew.json`, `master_equation_assembly.json`) одним CLI:
   `python -m lab.master_equation`. Тесты объединены в один файл
   `lab/tests/test_master_equation.py` (33 теста), методология — один документ
   `lab/docs/master_equation.md`.
2. **`lab/tornado_master_equation_lab/` — пакет переструктурирован как
   `tasks/`:** 21 папка-эксперимент, в каждой — код, `results/` с
   закоммиченными протоколами, README и офлайн-панель `panel.html`.
   Версионные имена (v5/v6/v7/v8/v19) переименованы в смысловые
   (em_scorecard, corner_flow, radar_abscissa, sounding_balance, collective…).
3. **Убраны все описания ограничений, версий, историй и стадий по всему
   репозиторию:** ни в README, ни в докстрингах, ни в протоколах JSON больше
   нет «frozen», «legacy», «milestone», «2.x», «этап», «v5…v19», списков
   «limitations». Все README на английском.
4. **Пути в протоколах приведены к актуальной структуре** (`lab_stages/…`
   → `tasks/<code>/…`), абсолютные пути убраны, числовые payload'ы всех
   протоколов не изменились (проверено побайтово, кроме полей времени).
5. Обновлены CI, `.github/README.md` (главная страница), панель консоли
   (теперь полностью на английском), ссылки в `app/` и `empirical/`.

## Проверено перед упаковкой

- `cd lab && PYTHONPATH=. python -m pytest tests -q` → **33 passed**
- `python -m lab.master_equation` дважды → протоколы в `lab/data/`
  воспроизводятся **байт-в-байт**
- `python tasks/pipeline/pipeline.py` → **26/26 блоков ok**
- `cd app && npm run selftest` → **7/7 selftests ok**, `tsc --noEmit` без ошибок
- `sha256sum -c SHA256SUMS.txt` → **125/125 OK**

## Как заменить (телефон, Termux)

```bash
# 1. распакуйте архив во временную папку (внутри сразу корень репозитория)
unzip tornado-lab_v3.zip -d /sdcard/tornado-stage

# 2. очистите текущий клон, КРОМЕ .git
cd tornado-lab   # ваш клон
find . -mindepth 1 -maxdepth 1 ! -name .git -exec rm -rf {} +

# 3. скопируйте новое дерево поверх (точка в конце важна)
cp -r /sdcard/tornado-stage/. .

# 4. закоммитьте и запушьте
git add -A
git commit -m "Restructure: one lab code, per-experiment research folders, narrative cleanup"
git push origin main
```

Файл REPLACE.md после замены можно удалить (он не нужен в репозитории)
или закоммитить — на CI он не влияет.
