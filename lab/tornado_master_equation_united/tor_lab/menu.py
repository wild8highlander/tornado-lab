# -*- coding: utf-8 -*-
"""The Tor - LAB interactive menu: main page + sub-menus, Storm-themed.

Pages are built from MenuItem buttons (see tor_lab.ui): arrow keys to move,
Enter to open, number keys to jump, Esc to go back. Without a TTY the same
pages degrade to numbered line input. The menu language (RU / EN / both) is
switched on the dedicated Language page and persisted in the session
settings; the legacy menu of master_equation.py remains available through
the "Классический прогон" page.

~RU~
Интерактивное меню Tor - LAB: главная страница и подменю в теме Storm.
Страницы собираются из кнопок MenuItem (см. tor_lab.ui): стрелки --
перемещение, Enter -- открыть, цифры -- быстрый переход, Esc -- назад.
Без TTY те же страницы откатываются к нумерованному строчному вводу.
Язык меню (RU / EN / оба) переключается на отдельной странице «Язык»
и сохраняется в настройках сеанса; классическое меню ядра
master_equation.py доступно через страницу «Классический прогон».
"""
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import List, Optional

import master_equation as me
from . import configs as lab_configs
from . import i18n
from . import scenes_ext
from . import theme
from .errors import print_error
from .runner import run_full
from .sweep import MENU_KNOBS, console_table as sweep_console_table, run_sweep, save_sweep
from .ui import (MenuItem, MenuPage, ask, ask_float, ask_int,
                 open_folder)

SETTINGS_FILE = Path(__file__).resolve().parent.parent / ".tor_lab_settings.json"


def load_settings() -> dict:
    """Read the session settings JSON (theme, language); {} when absent.

    ~RU~
    Прочитать JSON настроек сеанса (тема, язык); пустой dict, если файла нет.
    """
    try:
        return json.loads(SETTINGS_FILE.read_text(encoding="utf-8"))
    except Exception:
        return {}


def save_settings(**kwargs) -> None:
    """Update and persist a few session settings (never raises).

    ~RU~
    Обновить и сохранить несколько настроек сеанса (без исключений).
    """
    st = load_settings()
    st.update(kwargs)
    try:
        SETTINGS_FILE.write_text(json.dumps(st, ensure_ascii=False, indent=1),
                                 encoding="utf-8")
    except OSError:
        pass


class LabShell:
    """State of one menu session: config, profile, engine, last sweep.

    The shell owns the current LabConfig, the ScalingProfile built from it,
    the Sculta engine handle and the results folder; every sub-menu page is
    a method that constructs a MenuPage from this state.

    ~RU~
    Состояние одного сеанса меню: конфиг, профиль масштаба, движок,
    последний скан. Оболочка владеет текущим LabConfig, собранным из него
    ScalingProfile, дескриптором движка Sculta и папкой результатов; каждое
    подменю -- метод, собирающий MenuPage из этого состояния.
    """

    def __init__(self) -> None:
        self.cfg: lab_configs.LabConfig = lab_configs.load_config("default")
        theme.set_theme(self.cfg.theme)
        saved = load_settings()
        if saved.get("theme") in theme.THEMES:
            theme.set_theme(saved["theme"])
            self.cfg.theme = saved["theme"]
        if saved.get("lang"):
            try:
                i18n.set_language(saved["lang"])
            except ValueError:
                pass
        self.prof: me.ScalingProfile = lab_configs.apply_scaling(self.cfg)
        self.engine = me.ScultaEngine()
        self.project_dir = Path(__file__).resolve().parent.parent
        self.results_dir = self.project_dir / "results"
        self.last_sweep = None
        self.last_engines = None

    # -- status line ----------------------------------------------------------
    def status_rows(self) -> List[str]:
        """Three muted status lines printed under the banner (no versions).

        ~RU~
        Три приглушённые строки статуса под баннером (без номеров версий).
        """
        try:
            eng = self.engine.version()
        except me.ScultaEngineError:
            eng = i18n.t("scripts-only (engine binary not found)",
                         "scripts-only (бинарь движка не найден)")
        cfg_n = theme.accent(self.cfg.name, bold=True)
        rows = [f"  Tor LAB   движок/engine: {eng}",
                f"  конфиг/config: {cfg_n}   сетка SI: {self.prof.get('si_grid_nr')}x{self.prof.get('si_grid_nz')}, "
                f"сегменты сцены: {self.prof.get('scene_segs')}, "
                f"шкала: {self.cfg.timeline_seconds} с",
                f"  данные/data: {self.project_dir / 'data'}"]
        return rows

    # =======================================================================
    # Main page
    # =======================================================================
    def page_header(self) -> None:
        """Banner + status printed above the framed page on every render.

        ~RU~
        Баннер и статус, печатаемые над рамкой страницы при каждой отрисовке.
        """
        theme.print_banner(animated=False)
        print()
        for row in self.status_rows():
            print(theme.muted(row))
        print()

    def main_page(self) -> None:
        """The main menu loop: build the page, dispatch activated items.

        ~RU~
        Цикл главного меню: собрать страницу и диспатчить выбранные пункты.
        """
        items = [
            MenuItem("1", "Единая задача", "unified task: 50 checks in one run",
                     "\u25b6", self.sub_unified),
            MenuItem("2", "3D-лаборатория", "Sculta scenes: glb/png/svg",
                     "\u25c8", self.sub_3d),
            MenuItem("3", "Конфиги", "standard configs: fast..extreme",
                     "\u2699", self.sub_configs),
            MenuItem("4", "Масштабирование", "scaling console: no caps",
                     "\u21d5", self.sub_scaling),
            MenuItem("5", "Отчёты и результаты", "reports and results folders",
                     "\u2637", self.sub_reports),
            MenuItem("6", "Тема оформления", "theme: Storm / Midnight / Paper / Mono",
                     "\u2726", self.sub_theme),
            MenuItem("L", "Язык интерфейса", "language: RU / EN / both",
                     "\u25d1", self.sub_language),
            MenuItem("7", "Инфо по физике", "equations, letters, k-vector",
                     "\u2139", self.sub_info),
            MenuItem("8", "Классический прогон", "legacy: anchors + protocols",
                     "\u21ba", self.sub_legacy),
            MenuItem("9", "Сканирование чувствительности",
                     "sweep: knob vs solution metrics", "\u21d7", self.sub_sweep),
            MenuItem("E", "Физические движки", "4 standalone engines: spectral / "
                     "particles / filaments / buoyancy", "\u2699",
                     self.sub_engines),
            MenuItem("0", "Выход", "exit", "\u2715"),
        ]
        reader_loop = True
        while reader_loop:
            page = MenuPage("ГЛАВНОЕ МЕНЮ", "MAIN MENU", items,
                            header_fn=self.page_header)
            while True:
                try:
                    item = page.run()
                except KeyboardInterrupt:
                    item = None
                    print()
                if item is None:
                    return
                if item.key == "0":
                    print(theme.accent(i18n.t("  Bye!", "  До встречи!"),
                                       bold=True))
                    return
                self._dispatch(item)
                reader_loop = True
                break

    def _dispatch(self, item: MenuItem) -> None:
        """Run the action of an item, catching errors without a traceback.

        ~RU~
        Выполнить действие пункта, перехватывая ошибки без трейсбека.
        """
        if item.action is not None:
            try:
                item.action()
            except KeyboardInterrupt:
                print("\n" + theme.warnc(i18n.t("  interrupted",
                                                "  прервано")))
            except Exception as exc:
                print(theme.failc(f"  ! {i18n.t('error', 'ошибка')}: "
                                  f"{type(exc).__name__}: {exc}"))
            if sys.stdout.isatty():
                ask(i18n.t("back to menu [Enter]: ", "назад в меню [Enter]: "), "")

    # =======================================================================
    # Sub-menu 1: unified task
    # =======================================================================
    def sub_unified(self) -> None:
        """Sub-menu of the unified task: full run, verify-only, config, summary.

        ~RU~
        Подменю единой задачи: полный прогон, только проверка, конфиг, сводка.
        """
        items = [
            MenuItem("1", "Запустить полный прогон", "full run: checks + 3D + report",
                     "\u25b6", self.act_run_full),
            MenuItem("2", "Только проверка уравнения", "verification only, no 3D",
                     "\u2713", self.act_verify_only),
            MenuItem("3", "Выбрать конфиг", "pick one of configs/*.json",
                     "\u2699", self.pick_config),
            MenuItem("4", "Последний прогон", "show the latest run summary",
                     "\u23f1", self.act_last_summary),
            MenuItem("0", "Назад", "back"),
        ]
        self._submenu("ЕДИНАЯ ЗАДАЧА", "UNIFIED TASK", items)

    def act_run_full(self) -> None:
        """Run the full pipeline and print the run summary.

        ~RU~
        Запустить полный конвейер и напечатать сводку прогона.
        """
        theme.print_banner(animated=False)
        print()
        summary = run_full(self.cfg, sweep_result=self.last_sweep)
        print()
        print(theme.section_header("✓", "Прогон завершён", "run finished"))
        if summary.get("interrupted"):
            print("  " + theme.warnc(i18n.t(
                "interrupted, partial results kept",
                "прогон прерван, частичные результаты сохранены")))
        if summary.get("all_ok"):
            print("  " + theme.okc("ЕДИНАЯ ЗАДАЧА: ALL OK", bold=True))
        else:
            print("  " + theme.failc("ЕДИНАЯ ЗАДАЧА: " +
                                     i18n.t("FAILURES PRESENT", "ЕСТЬ ОШИБКИ")))
        print(f"  {i18n.t('results folder', 'папка результатов')}: "
              f"{theme.accent(summary['run_dir'], bold=True)}")
        print(f"  {i18n.t('report', 'отчёт')}: {summary['report']}")
        print(f"  {i18n.t('duration', 'длительность')}: {summary['duration_s']:.2f} с, "
              f"{i18n.t('files', 'файлов')}: {summary['n_files']}, "
              f"seed: {summary.get('seed')}")

    def act_verify_only(self) -> None:
        """Verify the master equation without 3D scenes or the report.

        ~RU~
        Проверить мастер-уравнение без 3D-сцен и отчёта.
        """
        prof = lab_configs.apply_scaling(self.cfg)
        me.unified_task(self.project_dir / "data", prof, me.ControlVector(),
                        write_report=True, out_dir=self.project_dir / "out")

    def pick_config(self) -> None:
        """Pick one of configs/*.json, show warnings and apply it.

        ~RU~
        Выбрать один из configs/*.json, показать предупреждения и применить.
        """
        paths = lab_configs.list_configs()
        if not paths:
            print(theme.warnc(i18n.t(
                "  configs/ is empty -- standard configs not found",
                "  configs/ пуст -- стандартные конфиги не найдены")))
            return
        items = [MenuItem(str(i + 1), p.stem, p.name) for i, p in enumerate(paths)]
        items.append(MenuItem("0", "Назад", "back"))

        def chooser() -> None:
            page = MenuPage("ВЫБОР КОНФИГА", "PICK CONFIG", items,
                            header_fn=self.page_header)
            while True:
                it = page.run()
                if it is None or it.key == "0":
                    return
                cfg = lab_configs.load_config(paths[int(it.key) - 1])
                for line in cfg.summary_lines():
                    print("  " + line)
                for w in lab_configs.cost_warnings(cfg):
                    print(theme.warnc(w))
                if ask(i18n.t("apply? [Y/n]: ", "применить? [Y/n]: "),
                       "y").lower() in ("y", "yes", "д"):
                    self.cfg = cfg
                    self.prof = lab_configs.apply_scaling(cfg)
                    theme.set_theme(cfg.theme)
                    save_settings(theme=cfg.theme)
                    print(theme.okc(f"  {i18n.t('config applied', 'применён конфиг')}: "
                                    f"{cfg.name}"))
                    return

        chooser()

    def act_last_summary(self) -> None:
        """Print the summary of the latest run (if any).

        ~RU~
        Напечатать сводку последнего прогона (если он был).
        """
        runs = sorted(self.results_dir.glob("run_*")) if self.results_dir.is_dir() else []
        if not runs:
            print(theme.warnc(i18n.t("  no runs yet", "  прогонов ещё не было")))
            return
        latest = runs[-1]
        sfile = latest / "data" / "summary.json"
        print(theme.accent2(f"  {i18n.t('latest run', 'последний прогон')}: "
                            f"{latest.name}", bold=True))
        if sfile.is_file():
            data = json.loads(sfile.read_text(encoding="utf-8"))
            print(f"  {i18n.t('config', 'конфиг')}: {data.get('config')}  "
                  f"ALL OK: {data.get('all_ok')}  "
                  f"{i18n.t('duration', 'длительность')}: {data.get('duration_s')} с")
            print(f"  {i18n.t('report', 'отчёт')}: {data.get('report')}")
        for name in ("data/physics_timeline.csv", "data/telemetry.json", "index.html"):
            f = latest / name
            if f.is_file():
                print(f"  {name}: {f.stat().st_size / 1024:.1f} KB")

    # =======================================================================
    # Sub-menu 2: 3D lab
    # =======================================================================
    def sub_3d(self) -> None:
        """Sub-menu of the 3D laboratory: engine status and scene rendering.

        ~RU~
        Подменю 3D-лаборатории: статус движка и рендер сцен.
        """
        items = [
            MenuItem("1", "Статус движка", "engine version and kits", "\u2139",
                     self.act_engine_status),
            MenuItem("2", "Рендер сцены", "render one scene", "\u25c8", self.act_render_scene),
            MenuItem("3", "Рендер всех сцен", "render every scene of the config",
                     "\u25c9", self.act_render_all),
            MenuItem("4", "Стоп-кадр по времени t", "choose evolution time t", "\u23f1",
                     self.act_scene_time),
            MenuItem("0", "Назад", "back"),
        ]
        self._submenu("3D-ЛАБОРАТОРИЯ", "SCULTA 3D LAB", items)

    def act_engine_status(self) -> None:
        """Print the Sculta engine version or the scripts-only fallback.

        ~RU~
        Напечатать версию движка Sculta или резервный режим scripts-only.
        """
        try:
            print(f"  {i18n.t('engine', 'движок')}: {self.engine.version()}")
        except me.ScultaEngineError as exc:
            print(theme.warnc(f"  {i18n.t('engine unavailable', 'движок недоступен')}: "
                              f"{exc.args[0].splitlines()[0]}"))
            print(theme.muted(i18n.t(
                "  scenes will be saved as .sculta scripts",
                "  сцены будут сохранены как .sculta-скрипты")))
        print(f"  {i18n.t('platform kit', 'платформенный комплект')}: "
              f"vendor/*{me.ScultaEngine._platform()}*")

    def act_render_scene(self) -> None:
        """Render one chosen scene into out/ with the configured formats.

        ~RU~
        Отрендерить одну выбранную сцену в out/ в заданных форматах.
        """
        scenes = list(me.SCENE_BUILDERS)
        items = [MenuItem(str(i + 1), SCENE_LABELS.get(s, (s, s))[0],
                          SCENE_LABELS.get(s, (s, s))[1])
                 for i, s in enumerate(scenes)]
        items.append(MenuItem("0", "Назад", "back"))
        page = MenuPage("ВЫБОР СЦЕНЫ", "PICK SCENE", items,
                        header_fn=self.page_header)
        it = page.run()
        if it is None or it.key == "0":
            return
        name = scenes[int(it.key) - 1]
        t = getattr(self, "_scene_time", self.cfg.scene_time_s)
        cfg_si = self.prof.si_config(me.SiConfig())
        meta = scenes_ext.generate_scene_lab(
            name, me.CorkscrewParams(), cfg_si, self.prof, t,
            self.project_dir / "out", ["glb", "png", "svg"], self.engine)
        print(f"  script: {meta['script']}")
        for fmt, path in meta.get("exports", {}).items():
            print(f"  export [{fmt}]: {path}")
        if meta.get("engine_error"):
            print(theme.failc("  engine: " + meta["engine_error"]))
        obs = meta.get("observation")
        if obs:
            for line in obs.splitlines()[:10]:
                print("    " + line)

    def act_render_all(self) -> None:
        """Render every scene of the current config sequentially.

        ~RU~
        Отрендерить все сцены текущего конфига последовательно.
        """
        cfg_si = self.prof.si_config(me.SiConfig())
        p = me.CorkscrewParams()
        t = getattr(self, "_scene_time", self.cfg.scene_time_s)
        out = self.project_dir / "out"
        for i, name in enumerate(self.cfg.scenes, 1):
            label = SCENE_LABELS.get(name, (name, name))
            print(f"  [{i}/{len(self.cfg.scenes)}] "
                  f"{label[1] if i18n.get_language() == 'en' else label[0]} ...")
            meta = scenes_ext.generate_scene_lab(name, p, cfg_si, self.prof, t,
                                                 out, ["glb", "png", "svg"], self.engine)
            for fmt, path in meta.get("exports", {}).items():
                print(f"    export [{fmt}]: {Path(path).name}")
            if meta.get("engine_error"):
                print(theme.failc("    engine: " + meta["engine_error"]))

    def act_scene_time(self) -> None:
        """Ask for the scene evolution time t (seconds) and remember it.

        ~RU~
        Запросить время эволюции сцены t (секунды) и запомнить его.
        """
        current = getattr(self, "_scene_time", self.cfg.scene_time_s)
        self._scene_time = ask_float(
            i18n.t(f"evolution time t, s (current {current}): ",
                   f"время эволюции t, с (текущее {current}): "), current)
        print(f"  t = {self._scene_time} с")

    # =======================================================================
    # Sub-menu 2b: independent physics engines
    # =======================================================================
    def sub_engines(self) -> None:
        """Sub-menu of the four standalone physics engines.

        Runs the cross-engine comparison on the current config's environment
        anchor (u_max, r0, nu), prints the console table and can attach the
        result to the next full report (Engines tab).

        ~RU~
        Подменю четырёх самостоятельных физических движков. Запускает
        кросс-сравнение на якоре среды текущего конфига (u_max, r0, nu),
        печатает консольную таблицу и может прикрепить результат к
        следующему полному отчёту (вкладка «Движки»).
        """
        items = [
            MenuItem("1", "Сравнение движков (60 с)",
                     "run the 4-engine comparison", "\u2699",
                     lambda: self._do_engines(60)),
            MenuItem("2", "Сравнение движков (120 с)",
                     "longer comparison horizon", "\u21d1",
                     lambda: self._do_engines(120)),
            MenuItem("3", "Своё время, с", "custom horizon in seconds", "\u23f1",
                     self._ask_engines),
            MenuItem("0", "Назад", "back"),
        ]
        self._submenu("ФИЗИЧЕСКИЕ ДВИЖКИ", "PHYSICS ENGINES", items)

    def _ask_engines(self) -> None:
        """Ask for a custom comparison horizon and run it.

        ~RU~
        Запросить своё время сравнения и выполнить его.
        """
        seconds = ask_int(i18n.t("horizon in seconds (10..600): ",
                                 "горизонт в секундах (10..600): "), 90)
        self._do_engines(max(10, min(600, seconds)))

    def _do_engines(self, seconds: int) -> None:
        """Run the engine comparison on the current environment anchor.

        The anchor triple (u_max, r0, nu) comes from the SI config of the
        session scaling profile; the result is printed, saved to
        ``out/engines_<s>s.json`` and optionally attached to the next full
        report.

        ~RU~
        Выполнить сравнение движков на якоре среды текущего сеанса. Якорная
        тройка (u_max, r0, nu) берётся из SI-конфига профиля масштабирования;
        результат печатается, сохраняется в ``out/engines_<s>s.json`` и по
        желанию прикрепляется к следующему полному отчёту.
        """
        from .engines_ext import (comparison_console_table, run_engine_comparison,
                                  save_engines_json)
        cfg_si = self.prof.si_config(me.SiConfig())
        result = run_engine_comparison(
            seconds=seconds, u_max=cfg_si.u_max_ref, rc0=cfg_si.r0_m,
            nu=me.CorkscrewParams().nu, quality="high")
        for line in comparison_console_table(result):
            print(line)
        out = self.project_dir / "out"
        path = save_engines_json(result, out / f"engines_{seconds}s.json")
        print(theme.okc(f"  {i18n.t('saved', 'сохранено')}: {path}"))
        if ask(i18n.t("attach to the next full report? [y/N]: ",
                      "прикрепить к следующему полному отчёту? [y/N]: "),
               "").lower() == "y":
            self.last_engines = result
            print(theme.okc(i18n.t(
                "  the comparison will join the report Engines tab",
                "  сравнение будет встроено во вкладку «Движки» отчёта")))

    # =======================================================================
    # Sub-menu 3: configs
    # =======================================================================
    def sub_configs(self) -> None:
        """Sub-menu of configs: list, apply, summary, editor.

        ~RU~
        Подменю конфигов: список, применение, сводка, редактор.
        """
        items = [
            MenuItem("1", "Список стандартных конфигов", "list configs/*.json",
                     "\u2630", self.act_list_configs),
            MenuItem("2", "Применить конфиг", "apply and show warnings",
                     "\u2713", self.pick_config),
            MenuItem("3", "Сводка текущего", "current config summary",
                     "\u2139", self.act_config_summary),
            MenuItem("4", "Редактор конфига", "edit numbers + save as custom_*.json",
                     "\u270e", self.act_edit_config),
            MenuItem("0", "Назад", "back"),
        ]
        self._submenu("КОНФИГИ", "CONFIGS", items)

    def act_edit_config(self) -> None:
        """Interactive editor: numbers of the current config, save as custom.

        The edits apply to the session immediately; saving persists a
        validated ``configs/custom_<name>.json``.

        ~RU~
        Интерактивный редактор: числа текущего конфига с сохранением в
        custom. Правки применяются к сеансу сразу; сохранение пишет
        провалидированный ``configs/custom_<name>.json``.
        """
        cfg = self.cfg
        print(theme.accent2(i18n.t("  Config editor", "  Редактор конфига"),
                            bold=True))
        cfg.timeline_seconds = max(0, min(3600, ask_int(
            f"timeline_seconds ({i18n.t('now', 'сейчас')} {cfg.timeline_seconds}): ",
            cfg.timeline_seconds)))
        cfg.scene_time_s = max(0.0, ask_float(
            f"scene_time_s ({i18n.t('now', 'сейчас')} {cfg.scene_time_s}): ",
            cfg.scene_time_s))
        cfg.render_size = max(128, min(4096, ask_int(
            f"render_size px ({i18n.t('now', 'сейчас')} {cfg.render_size}): ",
            cfg.render_size)))
        toggle = ask(i18n.t("include storm_cinematic? [y/N]: ",
                            "сцены storm_cinematic включить? [y/N]: "), "")
        if toggle.lower() == "y" and "storm_cinematic" not in cfg.scenes:
            cfg.scenes = cfg.scenes + ["storm_cinematic"]
        for w in lab_configs.cost_warnings(cfg):
            print(theme.warnc(w))
        if ask(i18n.t("save to configs/custom_*.json? [y/N]: ",
                      "сохранить в configs/custom_*.json? [y/N]: "),
               "").lower() == "y":
            name = ask(i18n.t("name (without .json): ", "имя (без .json): "),
                       "custom") or "custom"
            try:
                path = lab_configs.save_custom_config(cfg, name)
                print(theme.okc(f"  {i18n.t('saved', 'сохранено')}: {path}"))
            except OSError as exc:
                print_error(exc)
        else:
            print(theme.muted(i18n.t(
                "  session-only edit", "  изменён только текущий сеанс")))

    def act_list_configs(self) -> None:
        """Print every standard config with its title and description.

        ~RU~
        Напечатать все стандартные конфиги с заголовком и описанием.
        """
        for path in lab_configs.list_configs():
            cfg = lab_configs.load_config(path)
            print(f"  {theme.accent(cfg.name, bold=True):16s} -- {cfg.title}")
            print(f"    {cfg.description}")

    def act_config_summary(self) -> None:
        """Print the summary and cost warnings of the current config.

        ~RU~
        Напечатать сводку и предупреждения стоимости текущего конфига.
        """
        for line in self.cfg.summary_lines():
            print("  " + line)
        for w in lab_configs.cost_warnings(self.cfg):
            print(theme.warnc(w))

    # =======================================================================
    # Sub-menu 4: scaling
    # =======================================================================
    def sub_scaling(self) -> None:
        """Sub-menu of the scaling console: knobs have no upper caps.

        ~RU~
        Подменю консоли масштабирования: у ручек нет верхних пределов.
        """
        items = [
            MenuItem("1", "Показать все ручки", "show every knob", "\u2630",
                     self.act_show_knobs),
            MenuItem("2", "Изменить ручку", "change one knob (no caps)", "\u21d5",
                     self.act_edit_knob),
            MenuItem("3", "Сбросить переопределения", "reset overrides", "\u21ba",
                     self.act_reset_knobs),
            MenuItem("0", "Назад", "back"),
        ]
        self._submenu("МАСШТАБИРОВАНИЕ", "SCALING (no caps)", items)

    def act_show_knobs(self) -> None:
        """Print the scaling registry with current values and override marks.

        ~RU~
        Напечатать реестр масштабирования с текущими значениями и отметками
        переопределений.
        """
        for i, name in enumerate(me.SCALABLE_FIELDS, 1):
            spec = me.SCALABLE_FIELDS[name]
            cur = self.prof.get(name)
            mark = theme.accent("*") if name in self.prof.overrides else " "
            print(f"  {mark}{i:2d}) {name:14s} = {cur!r:>14}  -- {spec['label']}")

    def act_edit_knob(self) -> None:
        """Change one scaling knob interactively (validated, no caps).

        ~RU~
        Изменить одну ручку масштабирования интерактивно (с валидацией,
        без потолков).
        """
        self.act_show_knobs()
        names = list(me.SCALABLE_FIELDS)
        raw = ask(i18n.t("knob number (Enter -- back): ",
                         "номер ручки (Enter -- назад): "))
        if not raw.isdigit() or not (1 <= int(raw) <= len(names)):
            return
        name = names[int(raw) - 1]
        spec = me.SCALABLE_FIELDS[name]
        if spec["kind"] is int:
            value = ask_int(i18n.t(f"new integer value (current {self.prof.get(name)}): ",
                                   f"новое целое значение (текущее {self.prof.get(name)}): "),
                            self.prof.get(name))
        else:
            value = ask_float(i18n.t(f"new value (current {self.prof.get(name)}): ",
                                     f"новое значение (текущее {self.prof.get(name)}): "),
                              self.prof.get(name))
        print(me.scale_cost_estimate(name, value))
        if ask(i18n.t("apply? [y/N]: ", "применить? [y/N]: "), "").lower() == "y":
            self.prof.overrides[name] = spec["kind"](value)
            self.cfg.scaling[name] = spec["kind"](value)
            print(theme.okc(f"  {i18n.t('applied', 'применено')}: "
                            f"{name} = {self.prof.get(name)!r}"))

    def act_reset_knobs(self) -> None:
        """Clear every scaling override of the session.

        ~RU~
        Сбросить все переопределения масштабирования сеанса.
        """
        self.prof.overrides.clear()
        self.cfg.scaling.clear()
        print(theme.okc(i18n.t("  overrides cleared",
                               "  переопределения сброшены")))

    # =======================================================================
    # Sub-menu 5: reports
    # =======================================================================
    def sub_reports(self) -> None:
        """Sub-menu of reports: full run, folders, summaries, run browser.

        ~RU~
        Подменю отчётов: полный прогон, папки, сводки, браузер прогонов.
        """
        items = [
            MenuItem("1", "Собрать полный отчёт", "run the full pipeline now",
                     "\u2726", self.act_run_full),
            MenuItem("2", "Открыть папку результатов", "open results folder",
                     "\u2197", self.act_open_results),
            MenuItem("3", "Сводка последнего прогона", "latest summary",
                     "\u23f1", self.act_last_summary),
            MenuItem("4", "Браузер прогонов", "browse runs: open / verify / delete",
                     "\u2637", self.act_browse_runs),
            MenuItem("0", "Назад", "back"),
        ]
        self._submenu("ОТЧЁТЫ И РЕЗУЛЬТАТЫ", "REPORTS", items)

    def act_browse_runs(self) -> None:
        """Browse the last runs: open folder, verify SHA-256, delete.

        ~RU~
        Обзор последних прогонов: открыть папку, проверить SHA-256, удалить.
        """
        runs = sorted(self.results_dir.glob("run_*")) if self.results_dir.is_dir() else []
        runs = [r for r in runs if r.is_dir()]
        if not runs:
            print(theme.warnc(i18n.t("  no runs yet", "  прогонов ещё не было")))
            return
        runs.reverse()  # latest first
        shown = runs[:9]
        print(theme.accent2(i18n.t("  Runs (newest first):",
                                   "  Прогоны (новые сверху):"), bold=True))
        items = []
        for i, r in enumerate(shown, 1):
            sfile = r / "data" / "summary.json"
            meta = ""
            if sfile.is_file():
                try:
                    s = json.loads(sfile.read_text(encoding="utf-8"))
                    flag = "OK" if s.get("all_ok") else "FAIL"
                    if s.get("interrupted"):
                        flag = "PART"
                    meta = f"{s.get('config')} {flag} {s.get('duration_s')}с"
                except Exception:
                    meta = "?"
            items.append(MenuItem(str(i), r.name, meta))
        items.append(MenuItem("0", "Назад", "back"))
        page = MenuPage("БРАУЗЕР ПРОГОНОВ", "RUN BROWSER", items,
                        header_fn=self.page_header)
        it = page.run()
        if it is None or it.key == "0":
            return
        run = shown[int(it.key) - 1]
        print(theme.accent(f"  {i18n.t('selected', 'выбран')}: {run.name}"))
        print(i18n.t("  1) open folder   2) verify SHA256   3) delete",
                     "  1) открыть папку   2) проверить SHA256   3) удалить"))
        what = ask(i18n.t("action [1/2/3]: ", "действие [1/2/3]: "), "1")
        if what == "2":
            from .manifest import verify_sha256_sums
            res = verify_sha256_sums(run)
            print(theme.okc(f"  OK: {res['ok']}  FAIL: {res['bad']}  "
                            f"missing: {res['missing']}"))
        elif what == "3":
            if ask(i18n.t("really delete the run folder? [y/N]: ",
                          "точно удалить папку прогона? [y/N]: "),
                   "").lower() == "y":
                import shutil
                shutil.rmtree(run, ignore_errors=True)
                print(theme.okc(i18n.t("  deleted", "  удалено")))
        else:
            open_folder(str(run))

    def act_open_results(self) -> None:
        """Open the folder of the latest run in the file manager.

        ~RU~
        Открыть папку последнего прогона в файловом менеджере.
        """
        runs = sorted(self.results_dir.glob("run_*")) if self.results_dir.is_dir() else []
        if not runs:
            print(theme.warnc(i18n.t("  no runs yet", "  прогонов ещё не было")))
            return
        open_folder(str(runs[-1]))

    # =======================================================================
    # Sub-menu 6: theme
    # =======================================================================
    def sub_theme(self) -> None:
        """Sub-menu of console themes: Storm / Midnight / Paper / Mono.

        ~RU~
        Подменю тем консоли: Storm / Midnight / Paper / Mono.
        """
        items = [
            MenuItem("1", "Storm (индиго + электрик-циан)", "storm front palette",
                     "\u26c8", lambda: self._set_theme("storm")),
            MenuItem("2", "Midnight (глубокая ночь)", "near-black night storm",
                     "\u263e", lambda: self._set_theme("midnight")),
            MenuItem("3", "Paper (светлая, для печати)", "light printable",
                     "\u25a1", lambda: self._set_theme("paper")),
            MenuItem("4", "Mono (безопасный режим)", "plain, no color",
                     "\u25fb", lambda: self._set_theme("mono")),
            MenuItem("0", "Назад", "back"),
        ]
        self._submenu("ТЕМА", "THEME", items)

    def _set_theme(self, name: str) -> None:
        """Switch the console theme and persist it in the session settings.

        ~RU~
        Переключить тему консоли и сохранить её в настройках сеанса.
        """
        theme.set_theme(name)
        self.cfg.theme = name
        save_settings(theme=name)
        print(theme.okc(f"  {theme.get_theme()['title']}"))

    # =======================================================================
    # Sub-menu L: language
    # =======================================================================
    def sub_language(self) -> None:
        """Sub-menu of the UI/docstrings language: RU / EN / both.

        The choice is applied immediately (menu labels, section headers,
        banner tagline, ``help()``) and persisted in the session settings.

        ~RU~
        Подменю языка интерфейса и докстрингов: RU / EN / оба. Выбор
        применяется сразу (подписи меню, заголовки, подпись баннера,
        ``help()``) и сохраняется в настройках сеанса.
        """
        items = [
            MenuItem("1", "Русский", "Russian labels + docs", "\u25d1",
                     lambda: self._set_lang("ru")),
            MenuItem("2", "English", "English labels + docs", "\u25d1",
                     lambda: self._set_lang("en")),
            MenuItem("3", "Оба языка", "bilingual RU / EN (default)", "\u25d2",
                     lambda: self._set_lang("both")),
            MenuItem("0", "Назад", "back"),
        ]
        self._submenu("ЯЗЫК", "LANGUAGE", items)

    def _set_lang(self, lang: str) -> None:
        """Apply the language choice, persist it and confirm.

        ~RU~
        Применить выбор языка, сохранить его и подтвердить.
        """
        i18n.set_language(lang)
        save_settings(lang=lang)
        if lang == "ru":
            print(theme.okc("  язык: русский"))
        elif lang == "en":
            print(theme.okc("  language: English"))
        else:
            print(theme.okc("  язык: оба / language: both"))

    # =======================================================================
    # Sub-menu 7: info
    # =======================================================================
    def sub_info(self) -> None:
        """Sub-menu of physics info: equations, letters, k-vector, anchors.

        ~RU~
        Подменю физической справки: уравнения, буквы, вектор k, якоря.
        """
        items = [
            MenuItem("1", "Мастер-уравнения", "the three record forms", "\u2211",
                     self.act_eq),
            MenuItem("2", "Таблица букв оператора", "20-letter operator table", "\u2131",
                     self.act_letters),
            MenuItem("3", "Вектор управления k", "control vector", "k",
                     self.act_kvector),
            MenuItem("4", "Якорные протоколы", "committed anchors in data/", "\u2637",
                     self.act_anchors),
            MenuItem("0", "Назад", "back"),
        ]
        self._submenu("ИНФО ПО ФИЗИКЕ", "PHYSICS INFO", items)

    def act_eq(self) -> None:
        """Print the three master-equation record forms.

        ~RU~
        Напечатать три формы записи мастер-уравнения.
        """
        print(theme.accent2(i18n.t("  Master equation (dimensionless NS):",
                                   "  Мастер-уравнение (безразмерное НС):"),
                            bold=True))
        print("    " + me.MASTER_EQUATION_DIMENSIONLESS)
        print(theme.accent2(i18n.t("  Master equation (SI, finite volume):",
                                   "  Мастер-уравнение (SI, конечный объём):"),
                            bold=True))
        print("    " + me.MASTER_EQUATION_SI)
        print(theme.accent2(i18n.t("  Corkscrew closure:", "  Винтовое замыкание:"),
                            bold=True))
        print("    " + me.MASTER_EQUATION_CORKSCREW)

    def act_letters(self) -> None:
        """Print the master-operator letter table (all terms).

        ~RU~
        Напечатать таблицу букв мастер-оператора (все члены).
        """
        terms = me.master_operator_terms(me.ControlVector())
        print(i18n.t(f"  Master-operator letters ({len(terms)} terms):",
                     f"  Таблица букв мастер-оператора ({len(terms)} членов):"))
        for t in terms:
            print(f"    {t['term']:26s} | {t['family'][:32]:32s} | {t['formula'][:56]}")

    def act_kvector(self) -> None:
        """Print the control vector k (every parameter with its value).

        ~RU~
        Напечатать вектор управления k (все параметры со значениями).
        """
        k = me.ControlVector()
        for key, val in k.as_dict().items():
            print(f"  {key:22s} = {val}")

    def act_anchors(self) -> None:
        """List the committed anchor protocols in ``data/``.

        ~RU~
        Перечислить зафиксированные якорные протоколы в ``data/``.
        """
        files = sorted(q.name for q in (self.project_dir / "data").glob("*.json"))
        print(theme.muted("  " + ", ".join(files)))

    # =======================================================================
    # Sub-menu 8: legacy
    # =======================================================================
    def sub_legacy(self) -> None:
        """Sub-menu of the untouched physics core: anchors and its own menu.

        ~RU~
        Подменю нетронутого физического ядра: якоря и его собственное меню.
        """
        items = [
            MenuItem("1", "Прогон с записью якорей", "build + verify + write anchors",
                     "\u21ba", lambda: me._legacy_run(self.project_dir / "data", write=True)),
            MenuItem("2", "Только проверка", "verify and print only", "\u2713",
                     lambda: me._legacy_run(self.project_dir / "data", write=False)),
            MenuItem("3", "Меню ядра", "the core lab menu", "\u2630",
                     lambda: me.main_menu(self.project_dir / "data", self.prof,
                                          self.project_dir / "out")),
            MenuItem("0", "Назад", "back"),
        ]
        self._submenu("КЛАССИЧЕСКИЙ ПРОГОН", "LEGACY", items)

    # =======================================================================
    # Sub-menu 9: sensitivity sweep
    # =======================================================================
    def sub_sweep(self) -> None:
        """Sub-menu of the sensitivity sweep (physics knobs that bend curves).

        ~RU~
        Подменю сканирования чувствительности (физические ручки, гнущие
        кривые решений).
        """
        items = [MenuItem(str(i + 1), knob, knob, "\u21d7",
                          lambda knob=knob: self._do_sweep(knob))
                 for i, knob in enumerate(MENU_KNOBS)]
        items.append(MenuItem("0", "Назад", "back"))
        self._submenu("СКАНИРОВАНИЕ", "SWEEP (closed-form scan)", items)

    def _do_sweep(self, knob: str) -> None:
        """Ask for a comma-separated value list and run the scan.

        The result is printed as a console table, saved to JSON and may be
        attached to the next full report.

        ~RU~
        Запросить список значений через запятую и выполнить скан. Результат
        печатается таблицей, сохраняется в JSON и может быть прикреплён к
        следующему полному отчёту.
        """
        raw = ask(i18n.t("values, comma-separated (e.g. 700,1000,1400): ",
                         "значения через запятую (например 700,1000,1400): "), "")
        if not raw:
            return
        try:
            values = [v.strip() for v in raw.split(",") if v.strip()]
            result = run_sweep(knob, values, base_overrides=dict(self.cfg.scaling))
        except Exception as exc:
            print_error(exc)
            return
        for line in sweep_console_table(result):
            print(line)
        out = self.project_dir / "out"
        path = save_sweep(result, out / f"sweep_{knob}.json")
        print(theme.okc(f"  {i18n.t('saved', 'сохранено')}: {path}"))
        if ask(i18n.t("attach to the next full report? [y/N]: ",
                      "прикрепить к следующему полному отчёту? [y/N]: "),
               "").lower() == "y":
            self.last_sweep = result
            print(theme.okc(i18n.t("  the scan will join the report Sweep tab",
                                   "  скан будет встроен во вкладку Сканирование отчёта")))

    # =======================================================================
    # generic submenu runner
    # =======================================================================
    def _submenu(self, title_ru: str, title_en: str,
                 items: List[MenuItem]) -> None:
        """Run one sub-menu page until the user goes back.

        ~RU~
        Запустить одну страницу подменю, пока пользователь не вернётся назад.
        """
        page = MenuPage(title_ru, title_en, items, header_fn=self.page_header)
        while True:
            try:
                item = page.run()
            except KeyboardInterrupt:
                print()
                item = None
            if item is None or item.key == "0":
                return
            if item.action is None:
                continue
            try:
                item.action()
            except KeyboardInterrupt:
                print("\n" + theme.warnc(i18n.t("  interrupted", "  прервано")))
            except Exception as exc:
                print(theme.failc(f"  ! {i18n.t('error', 'ошибка')}: "
                                  f"{type(exc).__name__}: {exc}"))
            if sys.stdout.isatty():
                ask(i18n.t("back [Enter]: ", "назад [Enter]: "), "")


# bilingual titles of the six lab scenes (ru, en)
SCENE_LABELS = {
    "full": ("Полная сцена (воронка+спираль+обломки)", "Full tornado scene"),
    "corkscrew": ("Разрез винтового замыкания", "Corkscrew cutaway"),
    "kelvin": ("Кельвиновская волна", "Kelvin bending wave"),
    "needles": ("Пи-антенна (30 ярусов)", "Pi-antenna (30 tiers)"),
    "si_field": ("SI-поле (ядро и конденсация)", "SI field (core + funnel)"),
    "storm_cinematic": ("Storm Cinematic (молнии и пыль)", "Storm Cinematic (bolts + dust)"),
}


def run_menu() -> None:
    """Entry point of the interactive menu (builds LabShell and shows the
    main page).

    ~RU~
    Точка входа интерактивного меню (создаёт LabShell и показывает главную
    страницу).
    """
    shell = LabShell()
    shell.main_page()
