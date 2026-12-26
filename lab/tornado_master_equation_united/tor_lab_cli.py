#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Tor - \U0001f9ea LAB \U0001f9eb -- the shell of the tornado master equation lab.

One command does everything:

    python tor_lab_cli.py                 # interactive menu (TTY)
    python tor_lab_cli.py --run-all       # full run -> results/run_<stamp>/
    python tor_lab_cli.py --run-all --config cinematic
    python tor_lab_cli.py --run-all --seed 42 --sweep reynolds=700,1000,1400
    python tor_lab_cli.py --config fast_preview --run-all --out-root D:/tmp
    python tor_lab_cli.py --sweep si_radius_m=250,350,450   # standalone scan
    python tor_lab_cli.py --timeline      # print the 1 Hz physics timeline
    python tor_lab_cli.py --engine-status # Sculta engine status
    python tor_lab_cli.py --verify-last   # check SHA256SUMS of the latest run
    python tor_lab_cli.py --lang ru       # language: ru | en | both
    python tor_lab_cli.py --docs tor_lab.theme   # bilingual docs viewer
    python tor_lab_cli.py --legacy        # the original master_equation.py CLI

The physics core (master_equation.py) is untouched; this shell adds the
banner, the Storm/Midnight/Paper themes, the interactive menu with sub-menus
(config editor, run browser, sensitivity sweep, language page), the standard
configs, the run telemetry, the per-second raw timeline with derived
diagnostics, the 6 Sculta scenes (storm_cinematic included), the bilingual
RU/EN docstring engine with a runtime language switcher, the provenance
manifest with SHA-256 and the self-contained gzipped HTML report with a
cinematic playback engine.

~RU~
Tor - \U0001f9ea LAB \U0001f9eb -- оболочка лаборатории мастер-уравнения торнадо.

Одна команда делает всё (см. примеры выше). Физическое ядро
(master_equation.py) не тронуто; оболочка добавляет баннер, темы
Storm/Midnight/Paper, интерактивное меню с подменю (редактор конфигов,
браузер прогонов, сканирование, страница языка), стандартные конфиги,
телеметрию прогона, посекундную шкалу физики с производными диагностиками,
6 сцен Sculta (включая storm_cinematic), двуязычный RU/EN движок докстрингов
с переключателем языков, манифест провенанса с SHA-256 и автономный
сжатый HTML-отчёт с кинематографичным проигрывателем.
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

sys.path.insert(0, str(Path(__file__).resolve().parent))

import master_equation as me  # noqa: E402
from tor_lab import configs as lab_configs  # noqa: E402
from tor_lab import i18n  # noqa: E402
from tor_lab import scenes_ext  # noqa: E402  (registers storm_cinematic)
from tor_lab import theme  # noqa: E402
from tor_lab.telemetry import (physics_timeline,  # noqa: E402
                               save_timeline_csv, timeline_console_preview)
from tor_lab.runner import LAB_VERSION, run_full  # noqa: E402
from tor_lab.sweep import console_table as sweep_console_table  # noqa: E402
from tor_lab.sweep import run_sweep, save_sweep  # noqa: E402


def build_parser() -> argparse.ArgumentParser:
    """Build the argparse parser with every shell flag (bilingual help).

    ~RU~
    Собрать argparse-парсер со всеми флагами оболочки (двуязычная справка).
    """
    p = argparse.ArgumentParser(
        prog="tor_lab_cli",
        description="Tor - LAB: интерактивная оболочка лаборатории мастер-"
                    "уравнения торнадо / interactive shell of the tornado "
                    "master equation lab")
    p.add_argument("--run-all", action="store_true",
                   help="полный прогон: проверки + шкала 1 Гц + 6 сцен + отчёт "
                        "/ full run: checks + 1 Hz timeline + scenes + report")
    p.add_argument("--config", metavar="NAME", default="default",
                   help="стандартный конфиг / standard config: fast_preview | "
                        "default | precise | cinematic | extreme (или путь "
                        "к JSON / or a JSON path)")
    p.add_argument("--scale", action="append", default=[], metavar="NAME=VALUE",
                   help="переопределить ручку масштаба (повторяемо) / override "
                        "a scaling knob (repeatable)")
    p.add_argument("--sweep", metavar="KNOB=V1,V2,...",
                   help="сканирование чувствительности / sensitivity sweep; "
                        "без --run-all -- только скан / scan only without "
                        "--run-all, with --run-all embedded into the report")
    p.add_argument("--seed", type=int, default=None, metavar="N",
                   help="фиксировать seed прогона (попадает в манифест и отчёт) "
                        "/ fix the run seed (recorded in manifest and report)")
    p.add_argument("--out-root", metavar="DIR",
                   help="куда класть папки run_* (по умолчанию results/) / "
                        "where to put run_* folders (default results/)")
    p.add_argument("--timeline", action="store_true",
                   help="напечатать физическую шкалу 1 Гц и выйти / print the "
                        "1 Hz physics timeline and exit")
    p.add_argument("--engine-status", action="store_true",
                   help="статус движка Sculta и выход / Sculta engine status "
                        "and exit")
    p.add_argument("--verify-last", action="store_true",
                   help="проверить SHA256SUMS.txt последнего прогона / verify "
                        "the latest run's SHA256SUMS.txt")
    p.add_argument("--engines", action="store_true",
                   help="сравнение 4 независимых физических движков и выход / "
                        "4 independent physics engines cross-check, then exit")
    p.add_argument("--engine-seconds", type=int, default=60, metavar="S",
                   help="горизонт сравнения движков в секундах (по умолчанию 60) "
                        "/ engine comparison horizon in seconds (default 60)")
    p.add_argument("--version", action="store_true",
                   help="версии Tor LAB и ядра и выход / Tor LAB and core "
                        "versions, then exit")
    p.add_argument("--lang", choices=["ru", "en", "both"], default=None,
                   help="язык документации и интерфейса / docs and UI language: "
                        "ru | en | both (default: TOR_LANG or both)")
    p.add_argument("--docs", nargs="?", const="", default=None,
                   metavar="TARGET",
                   help="показать двуязычную документацию: пусто -- индекс "
                        "модулей, tor_lab.theme -- модуль, "
                        "tor_lab.theme.print_banner -- функция / bilingual "
                        "docs: empty -- module index, dotted path -- one object")
    p.add_argument("--menu", action="store_true",
                   help="открыть меню (по умолчанию на TTY) / open the menu "
                        "(default on a TTY)")
    p.add_argument("--legacy", action="store_true",
                   help="передать управление оригинальному master_equation.main() "
                        "/ pass control to the original master_equation.main()")
    p.add_argument("--no-banner", action="store_true",
                   help="без баннера и анимаций / no banner or animations")
    p.add_argument("--no-color", action="store_true",
                   help="выключить ANSI-цвета / disable ANSI colors")
    p.add_argument("--quiet", action="store_true",
                   help="минимум печати (без баннера/прогресса) / minimal "
                        "printing (no banner/progress)")
    p.add_argument("--theme", choices=sorted(theme.THEMES), default=None,
                   help="тема оформления (по умолчанию storm) / decoration "
                        "theme (default storm)")
    return p


def _latest_run(out_root: Optional[Path]) -> Optional[Path]:
    """Return the newest ``run_*`` folder of the results root (or None).

    ~RU~
    Вернуть самую свежую папку ``run_*`` в корне результатов (или None).
    """
    root = Path(out_root) if out_root else Path(__file__).resolve().parent / "results"
    runs = sorted(root.glob("run_*")) if root.is_dir() else []
    return runs[-1] if runs else None


def _parse_sweep(spec: str):
    """Split ``--sweep KNOB=V1,V2,...`` into ``(knob, values)`` (fail fast).

    ~RU~
    Разобрать ``--sweep KNOB=V1,V2,...`` в ``(ручка, значения)`` (с быстрым
    падением при ошибке формата).
    """
    knob, _, values = spec.partition("=")
    if not _:
        raise SystemExit("--sweep ожидает KNOB=V1,V2,... получено " + repr(spec))
    vals = [v.strip() for v in values.split(",") if v.strip()]
    if not vals:
        raise SystemExit("--sweep: пустой список значений")
    return knob.strip(), vals


def main(argv=None) -> None:
    """CLI entry point: dispatch every flag, otherwise open the menu.

    Unknown flags are accepted ONLY together with ``--legacy``: they belong
    to the legacy master_equation CLI and are forwarded to it (regression
    fix: ``--legacy --no-menu`` used to die with "unrecognized arguments"
    before ever reaching the core).

    ~RU~
    Точка входа CLI: диспатчит все флаги, иначе открывает меню. Неизвестные
    флаги допускаются ТОЛЬКО вместе с ``--legacy``: они принадлежат легаси-
    CLI ядра master_equation и передаются ему.
    """
    args, unknown = build_parser().parse_known_args(argv)
    if unknown and not args.legacy:
        build_parser().error("unrecognized arguments: " + " ".join(unknown))
    if args.no_color:
        os.environ["TOR_LAB_NO_COLOR"] = "1"
    if args.no_banner or args.quiet:
        os.environ["TOR_LAB_FAST"] = "1"
    if args.theme:
        theme.set_theme(args.theme)
    if args.lang:
        i18n.set_language(args.lang)

    # -- bilingual docs viewer ------------------------------------------------
    if args.docs is not None:
        if not args.quiet and os.environ.get("TOR_LAB_FAST") != "1":
            theme.print_banner(animated=False)
            print()
        try:
            print(i18n.format_docs(args.docs))
        except ValueError as exc:
            print(theme.warnc(f"  ! {exc}"))
            sys.exit(1)
        return

    # -- passthrough to the untouched physics core ---------------------------
    if args.legacy:
        # Regression fix: the old code passed sys.argv[1:] verbatim, so the
        # --legacy flag itself reached master_equation's argparse and every
        # --legacy invocation died with "unrecognized arguments" (exit 2).
        legacy_argv = [a for a in sys.argv[1:] if a != "--legacy"]
        me.main(legacy_argv)
        return

    if args.version:
        theme.print_banner(animated=False)
        print(f"  Tor LAB shell: {LAB_VERSION}")
        print(f"  python: {sys.version.split()[0]}")
        print("  physics core: master_equation.py (unchanged, byte-identical)")
        return

    if args.engine_status:
        theme.print_banner(animated=False)
        engine = me.ScultaEngine()
        try:
            print(f"  движок Sculta: {engine.version()}")
        except me.ScultaEngineError as exc:
            print(theme.warnc("  движок недоступен: " + exc.args[0].splitlines()[0]))
            print(theme.muted("  режим scripts-only: сцены сохраняются как .sculta"))
        print(f"  платформенный комплект: vendor/*{me.ScultaEngine._platform()}*")
        return

    if args.engines:
        from tor_lab.engines_ext import (comparison_console_table,
                                         run_engine_comparison,
                                         save_engines_json)
        from tor_lab.runner import effective_nu
        cfg = lab_configs.load_config(args.config)
        prof = lab_configs.apply_scaling(cfg)
        cfg_si = prof.si_config(me.SiConfig())
        # reynolds actually drives the engines now: nu = 1/Re
        reynolds = float(prof.get("reynolds"))
        nu_eff = effective_nu(reynolds)
        res = run_engine_comparison(
            seconds=max(10, min(600, args.engine_seconds)),
            u_max=cfg_si.u_max_ref, rc0=cfg_si.r0_m,
            nu=nu_eff, quality="high")
        theme.print_banner(animated=False)
        print(theme.section_header("\u2699", "Независимые физические движки",
                                   "independent physics engines"))
        print(f"  Re = {reynolds:g} -> nu = 1/Re = {nu_eff:.3e} m^2/s")
        for line in comparison_console_table(res):
            print(line)
        out = Path(args.out_root or "out")
        path = save_engines_json(res, out / f"engines_{args.engine_seconds}s.json")
        print(f"  JSON: {path}")
        return

    if args.verify_last:
        from tor_lab.manifest import verify_sha256_sums
        run = _latest_run(args.out_root)
        if run is None:
            print(theme.warnc("  прогонов ещё не было / no runs yet"))
            sys.exit(1)
        res = verify_sha256_sums(run)
        print(theme.accent2(f"  проверка {run.name}:", bold=True))
        print(theme.okc(f"  OK: {res['ok']}") + theme.muted(
            f"   BAD: {res['bad']}   missing: {res['missing']}"))
        sys.exit(0 if (res["bad"] == 0 and res["missing"] == 0 and res["ok"] > 0) else 1)

    if args.timeline:
        cfg = lab_configs.load_config(args.config)
        if args.scale:
            from master_equation import ScalingProfile
            prof = ScalingProfile.from_pairs(args.scale)
        else:
            prof = lab_configs.apply_scaling(cfg)
        cfg_si = prof.si_config(me.SiConfig())
        rows = physics_timeline(me.CorkscrewParams(), cfg_si,
                                seconds=cfg.timeline_seconds)
        timeline_console_preview(rows)
        out = Path(args.out_root or "out")
        save_timeline_csv(rows, out / "physics_timeline.csv")
        print(f"  CSV: {out / 'physics_timeline.csv'}")
        return

    sweep_result = None
    if args.sweep:
        knob, values = _parse_sweep(args.sweep)
        cfg0 = lab_configs.load_config(args.config)
        sweep_result = run_sweep(knob, values, base_overrides=dict(cfg0.scaling))
        for line in sweep_console_table(sweep_result):
            print(line)
        out = Path(args.out_root or "out")
        save_sweep(sweep_result, out / f"sweep_{knob}.json")
        print(f"  JSON: {out / ('sweep_' + knob + '.json')}")
        if not args.run_all:
            return

    if args.run_all:
        cfg = lab_configs.load_config(args.config)
        if args.scale:
            cfg.scaling.update(
                dict(ScalingPairParser(args.scale)))
        summary = run_full(cfg, out_root=Path(args.out_root) if args.out_root else None,
                           seed=args.seed, sweep_result=sweep_result,
                           quiet_banner=bool(args.quiet))
        if summary.get("interrupted"):
            print(theme.warnc("  прогон прерван / run interrupted"))
            sys.exit(130)
        if not summary.get("all_ok"):
            sys.exit(1)
        return

    # -- menu ------------------------------------------------------------------
    if args.menu or sys.stdin.isatty():
        from tor_lab.menu import run_menu
        theme.print_banner()
        print()
        run_menu()
        return

    # non-TTY without flags: explain, do not surprise
    theme.print_banner(animated=False)
    print()
    print("  нет TTY -- интерактивное меню недоступно / no TTY for the menu")
    print("  варианты / options:")
    print("    --run-all                 полный прогон с папкой результатов")
    print("    --config NAME             стандартный конфиг (fast_preview..extreme)")
    print("    --sweep KNOB=V1,V2,...    сканирование чувствительности")
    print("    --seed N                  фиксировать seed прогона")
    print("    --timeline                шкала физики 1 Гц")
    print("    --engine-status           статус движка Sculta")
    print("    --verify-last             проверить SHA256SUMS последнего прогона")
    print("    --lang ru|en|both         язык документации и интерфейса")
    print("    --docs tor_lab.theme      двуязычная документация модулей")
    print("    --legacy                  оригинальный CLI master_equation.py")


def ScalingPairParser(pairs: Optional[Sequence[str]]) -> Dict[str, Any]:
    """Parse name=value pairs -> dict (validated by ScalingProfile).

    ~RU~
    Разобрать пары name=value в словарь (валидация через ScalingProfile).
    """
    out: Dict[str, Any] = {}
    for pair in pairs or []:
        name, sep, raw = pair.partition("=")
        if not sep:
            raise SystemExit(f"--scale ожидает name=value, получено {pair!r}")
        out[name.strip()] = raw.strip()
    import master_equation as _me
    prof = _me.ScalingProfile(overrides=dict(out))
    return {k: prof.get(k) for k in out}


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        print("\n" + theme.warnc("прервано / interrupted"))
        sys.exit(130)
