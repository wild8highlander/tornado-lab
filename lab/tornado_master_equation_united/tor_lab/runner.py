# -*- coding: utf-8 -*-
"""The one-command full run of Tor - LAB.

``run_full(config)`` executes the whole laboratory and produces one results
folder::

    results/run_YYYYmmdd_HHMMSS/
      index.html                      full interactive report (3D inside)
      config_used.json                the exact config of this run
      data/unified_task_report.json   all 50 checks with full details
      data/physics_timeline.csv       raw per-second solved state
      data/physics_timeline.json      same, JSON
      data/telemetry.json             wall-clock telemetry, 1 Hz + events
      data/scene_meta.json            Sculta scene metadata
      data/summary.json               short run summary
      scenes/scene_*.{glb,png,svg,sculta}
      logs/run.log                    full log with timestamps

master_equation.py stays byte-identical: the runner drives its public API.

~RU~
Полный прогон Tor - LAB одной командой. ``run_full(config)`` выполняет всю
лабораторию и собирает одну папку результатов (см. дерево выше): единая
задача с проверками, физическая шкала 1 Гц, 3D-сцены, автономный
HTML-отчёт, манифест провенанса с SHA-256 и полный лог с метками времени.
Файл master_equation.py остаётся байт-в-байт неизменным: раннер управляет
только его публичным API.
"""
from __future__ import annotations

import json
import random
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional

import master_equation as me
from . import scenes_ext  # registers storm_cinematic
from . import theme
from . import sparkline
from .configs import LabConfig, apply_scaling, cost_warnings
from .diagnostics import write_data_dictionary_csv
from .errors import print_error
from .engines_ext import (comparison_console_table,  # noqa: F401 re-export
                          run_engine_comparison, save_engines_json)
from .manifest import (build_manifest, sha256_text, write_manifest,
                       write_sha256_sums)
from .report import SCENE_TITLES, gather_report_data, build_report_html
from .telemetry import (Telemetry, column_values, physics_timeline,
                        save_timeline_csv, save_timeline_json,
                        timeline_console_preview)

RUNNER_VERSION = "tor-lab-2.0"
LAB_VERSION = "2.0"


def effective_nu(reynolds: float) -> float:
    """Kinematic viscosity of the dimensionless master equation: nu = 1/Re.

    Regression fix: the ``reynolds`` scaling knob was parsed, swept and
    stored but never participated in any calculation. The four standalone
    engines now receive ``nu = 1/Re`` exactly as the master-equation
    statement ``nu = 1/Re`` promises. The analytic corkscrew layer keeps its
    own design turbulent viscosity (CorkscrewParams.nu), so the committed
    anchors stay byte-identical.

    ~RU~
    Кинематическая вязкость безразмерного мастер-уравнения: nu = 1/Re.
    Ручка масштаба ``reynolds`` раньше нигде не участвовала в расчётах;
    теперь четыре независимых движка получают nu = 1/Re, как и заявлено в
    мастер-уравнении. Аналитический слой винта хранит собственную
    турбулентную вязкость, поэтому якорные протоколы остаются
    байт-в-байт.
    """
    re = float(reynolds)
    if re <= 0.0:
        raise ValueError(f"reynolds must be positive, got {re!r}")
    return 1.0 / re


class Tee:
    """Copy everything printed to stdout into the run log with timestamps.

    While active the Tee REPLACES ``sys.stdout``: every ``print()`` of the
    pipeline goes to the console and, line by line, into ``logs/run.log``
    prefixed with ``[seconds]`` since the run started. ``text()`` and
    ``close()`` return the full log; ``close()`` also restores the original
    stdout and is idempotent.

    ~RU~
    Копировать всё напечатанное в stdout в лог прогона с метками времени.
    Пока Tee активен, он ЗАМЕНЯЕТ ``sys.stdout``: каждый ``print()``
    конвейера идёт в консоль и построчно в ``logs/run.log`` с префиксом
    ``[секунды]`` от старта прогона. ``text()`` и ``close()`` возвращают
    полный лог; ``close()`` также восстанавливает исходный stdout и
    идемпотентен.
    """

    def __init__(self, log_path: Path) -> None:
        self._orig = sys.stdout
        log_path.parent.mkdir(parents=True, exist_ok=True)
        self._file = open(log_path, "a", encoding="utf-8")
        self.t0 = time.time()
        self.lines: List[str] = []
        self._buf = ""
        sys.stdout = self  # capture every print() of the pipeline

    def write(self, text: str) -> None:
        """Forward a chunk to the real stdout and to the log line buffer.

        ~RU~
        Перенаправить кусок текста в настоящий stdout и в буфер строк лога.
        """
        self._orig.write(text)
        self._buf += text
        while "\n" in self._buf:
            line, self._buf = self._buf.split("\n", 1)
            if line.strip():
                stamped = f"[{time.time() - self.t0:8.3f}] {line}"
                self.lines.append(stamped)
                self._file.write(stamped + "\n")
            else:
                self.lines.append("")
                self._file.write("\n")
        self._file.flush()

    def flush(self) -> None:
        """Flush both the real stdout and the log file.

        ~RU~
        Сбросить буферы настоящего stdout и файла лога.
        """
        self._orig.flush()
        self._file.flush()

    def text(self) -> str:
        """Flush the pending buffer into the line list and return all lines.

        ~RU~
        Сбросить ожидающий буфер в список строк и вернуть весь лог.
        """
        if self._buf:
            if self._buf.strip():
                self.lines.append(f"[{time.time() - self.t0:8.3f}] {self._buf}")
            self._buf = ""
        return "\n".join(self.lines)

    def close(self) -> str:
        """Finalize the log, restore stdout and return the whole text
        (safe to call more than once).

        ~RU~
        Завершить лог, вернуть исходный stdout и вернуть весь текст
        (повторный вызов безопасен).
        """
        if getattr(self, "_closed", False):
            return "\n".join(self.lines)
        self._closed = True
        if self._buf.strip():
            self.lines.append(f"[{time.time() - self.t0:8.3f}] {self._buf}")
            self._file.write(self.lines[-1] + "\n")
            self._buf = ""
        sys.stdout = self._orig
        self._file.close()
        return "\n".join(self.lines)

    def isatty(self) -> bool:  # pragma: no cover - passthrough
        """Passthrough ``isatty`` of the real stdout.

        ~RU~
        Прозрачный ``isatty`` настоящего stdout.
        """
        try:
            return self._orig.isatty()
        except Exception:
            return False

    def __getattr__(self, name):  # passthrough for the real stdout API
        return getattr(self._orig, name)


def _unified_full(data_dir: Path, prof, k, tele: Telemetry) -> Dict[str, Any]:
    """The unified task with every check kept for the HTML report.

    Mirrors master_equation.unified_task exactly (same order, same prints)
    but retains the full check lists.

    ~RU~
    Единая задача с сохранением всех проверок для HTML-отчёта. Точно
    повторяет master_equation.unified_task (тот же порядок, те же печати),
    но удерживает полные списки проверок.
    """
    p = me.CorkscrewParams()
    cfg = prof.si_config(me.SiConfig())

    print("UNIFIED TASK: the whole master equation in one coupled run")
    print(f"  scaling: si grid {cfg.nr}x{cfg.nz}, z-stations "
          f"{int(prof.get('z_stations'))}, helix quadrature {int(prof.get('helix_quad_n'))}")

    with tele.stage("unified: corkscrew identities (T2/W/K/H)"):
        cork = me.build_protocol(p)
    v = cork["verification"]
    print(f"  all_ok = {v['all_ok']} ({v['n_checks']} identities)")
    tele.bump("corkscrew_checks", v["n_checks"])
    for c in v["checks"]:
        print(f"    [{'OK ' if c['ok'] else 'FAIL'}] {c['letter']:3s} "
              f"{c['identity'][:66]:66s} err={c['abs_error']:.3e}")

    with tele.stage("unified: master-operator letters vs anchors"):
        letters = me.master_verification(Path(data_dir))
    print(f"  all_ok = {letters['all_ok']} ({len(letters['checks'])} letters)")
    tele.bump("letter_checks", len(letters["checks"]))
    for c in letters["checks"]:
        ae = c.get("abs_error")
        err = "n/a" if ae is None else f"{ae:.3e}"
        print(f"    [{'OK ' if c['ok'] else 'FAIL'}] {c.get('letter', ''):14s} "
              f"{c.get('identity', '')[:60]:60s} err={err}")

    with tele.stage("unified: precise solvers (quad/DOP853/brentq/eigen)"):
        precise = me.precise_solver_verification(
            p, cfg, z_points=int(prof.get("z_stations")),
            helix_quad_n=int(prof.get("helix_quad_n")))
    print(f"  all_ok = {precise['all_ok']} ({precise['n_checks']} solver checks)")
    tele.bump("precise_checks", precise["n_checks"])
    for c in precise["checks"]:
        flag = "OK " if c["ok"] else "FAIL"
        print(f"    [{flag}] {c['letter']:7s} {c['identity'][:58]:58s} "
              f"err={c['abs_error']:.3e}  ({c['solver']})")
    m = precise["si_metrics"]
    print(f"  cyclostrophic residual = {m['cyclostrophic_residual_pa_per_m']:.3e} Pa/m; "
          f"div u RMS = {m['divergence_rms_1_s']:.2e} 1/s")
    print(f"  u_theta max = {m['u_theta_max_ms']:.3f} m/s; "
          f"R_funnel max = {m['r_funnel_max_m']:.3f} m; "
          f"Delta p min = {m['delta_p_min_pa']:.1f} Pa")

    with tele.stage("unified: empirical benchmark vs observed anchors"):
        bench = me.empirical_benchmark(Path(data_dir))
    me.print_benchmark(bench)
    tele.bump("benchmark_rows", len(bench["rows"]))

    all_ok = bool(v["all_ok"] and letters["all_ok"] and precise["all_ok"]
                  and bench["all_ok"])
    print(f"\nUNIFIED TASK RESULT: {'ALL OK' if all_ok else 'FAILURES PRESENT'} "
          f"({v['n_checks']} + {len(letters['checks'])} + {precise['n_checks']} + "
          f"{len(bench['rows'])} checks)")

    return {
        "task": "unified_master_equation_verification",
        "all_ok": all_ok,
        "counts": {
            "corkscrew": v["n_checks"],
            "letters": len(letters["checks"]),
            "precise": precise["n_checks"],
            "benchmark": len(bench["rows"]),
        },
        "groups": [
            {"name": "Винтовые тождества", "en": "corkscrew identities (T2/W/K/H)",
             "checks": [_json_check(c) for c in v["checks"]]},
            {"name": "Буквы против якорей", "en": "master-operator letters vs committed anchors",
             "checks": [_json_check(c) for c in letters["checks"]]},
            {"name": "Точные решатели", "en": "precise solvers: quad, DOP853, brentq/Newton, eigensolver",
             "checks": [_json_check(c) for c in precise["checks"]]},
        ],
        "precise_solvers": {
            "all_ok": precise["all_ok"], "n_checks": precise["n_checks"],
            "solvers": precise.get("solvers"),
            "si_metrics": _jsonable_m(precise.get("si_metrics")),
        },
        "si_metrics": _jsonable_m(precise.get("si_metrics")),
        "benchmark": {"all_ok": bench["all_ok"],
                      "rows": [_jsonable_m(r) for r in bench["rows"]]},
        "corkscrew_summary": {
            "all_ok": v["all_ok"], "n_checks": v["n_checks"],
            "unified_state": _jsonable_m(me.unified_state_summary(p)),
        },
    }


def _json_check(c: Dict[str, Any]) -> Dict[str, Any]:
    """Reduce one check dict to the JSON-safe keys the report renders.

    ~RU~
    Сократить словарь проверки до JSON-безопасных ключей отчёта.
    """
    keep = {}
    for key in ("letter", "identity", "ok", "abs_error", "rel_error", "solver", "value"):
        if key in c:
            val = c[key]
            keep[key] = val if isinstance(val, (bool, int, str)) or val is None \
                else (float(val) if isinstance(val, (float,)) else str(val))
    return keep


def _jsonable_m(obj: Any) -> Any:
    """Recursively convert numpy/exotic values into JSON-safe primitives.

    ~RU~
    Рекурсивно преобразовать numpy/экзотические значения в JSON-безопасные
    примитивы.
    """
    if isinstance(obj, dict):
        return {str(k): _jsonable_m(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_jsonable_m(v) for v in obj]
    if isinstance(obj, float):
        return obj if (obj == obj and abs(obj) != float("inf")) else str(obj)
    if isinstance(obj, (int, str, bool)) or obj is None:
        return obj
    return str(obj)


def run_full(config: LabConfig, *, out_root: Optional[Path] = None,
             quiet_banner: bool = False, seed: Optional[int] = None,
             sweep_result: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    """Execute the complete lab pipeline and return the run summary dict.

    Deterministic provenance: ``seed`` (explicit or auto-generated) is
    recorded in the manifest and drives the report's decorative RNG.
    ``sweep_result`` (from tor_lab.sweep.run_sweep) is embedded into the
    report's Sweep tab when provided. A Ctrl+C is caught gracefully:
    everything computed so far is kept, ``summary['interrupted']`` is set
    and the partial folder is finalized with the same manifest + checksums
    as a full run.

    ~RU~
    Выполнить полный конвейер лаборатории и вернуть сводку прогона.
    Детерминированный провенанс: ``seed`` (явный или автосгенерированный)
    попадает в манифест и управляет декоративным RNG отчёта;
    ``sweep_result`` (из tor_lab.sweep.run_sweep) встраивается во вкладку
    «Сканирование». Ctrl+C перехватывается мягко: всё вычисленное
    сохраняется, ``summary['interrupted']`` взводится, а частичная папка
    финализируется тем же манифестом и контрольными суммами.
    """
    theme.set_theme(config.theme)
    project_dir = Path(__file__).resolve().parent.parent
    out_root = Path(out_root or project_dir / "results")
    run_label = time.strftime("run_%Y%m%d_%H%M%S")
    run_dir = out_root / run_label
    (run_dir / "data").mkdir(parents=True, exist_ok=True)
    (run_dir / "scenes").mkdir(parents=True, exist_ok=True)
    (run_dir / "logs").mkdir(parents=True, exist_ok=True)

    if seed is None:
        seed = random.SystemRandom().randrange(1, 2 ** 31 - 1)

    tee = Tee(run_dir / "logs" / "run.log")
    tele = Telemetry(run_label=run_label, config_name=config.name)
    tele.start()
    started = time.time()

    summary: Dict[str, Any] = {"run_label": run_label, "config": config.name,
                               "runner": RUNNER_VERSION, "version": LAB_VERSION,
                               "seed": int(seed)}
    try:
        if not quiet_banner:
            theme.print_banner()
        print(theme.section_header("⚙", "Полный прогон лаборатории", "full lab run"))
        for line in config.summary_lines():
            print("  " + line)
        for w in cost_warnings(config):
            print(theme.warnc(w))

        try:
            _run_body(config, project_dir, run_dir, run_label, summary, tele,
                      tee, started, seed, sweep_result)
        except KeyboardInterrupt:
            summary["interrupted"] = True
            summary["all_ok"] = False
            tele.log_event("interrupted", note="Ctrl+C caught; partial results kept")
            print("\n" + theme.warnc("  прервано: сохраняю всё вычисленное "
                                      "/ interrupted: keeping partial results"))
        return summary
    except BaseException as exc:  # surface shell bugs without losing the log
        if not isinstance(exc, KeyboardInterrupt):
            try:
                print_error(exc)
            except Exception:
                pass
            summary["shell_error"] = f"{type(exc).__name__}: {exc}"
        raise
    finally:
        tele.stop()
        tele_path = run_dir / "data" / "telemetry.json"
        try:
            if not tele_path.exists():
                tele.save(tele_path)
        except OSError:
            pass
        log_text = tee.close()
        # full runs self-finalize inside the body; partial/interrupted runs
        # get dictionary + manifest + checksums here
        if summary.get("interrupted") or not (run_dir / "index.html").exists():
            try:
                _finalize(run_dir, summary, config, seed, log_text)
            except Exception as exc:
                try:
                    print_error(exc)
                except Exception:
                    pass


def _run_body(config: LabConfig, project_dir: Path, run_dir: Path,
              run_label: str, summary: Dict[str, Any], tele: Telemetry,
              tee: "Tee", started: float, seed: int,
              sweep_result: Optional[Dict[str, Any]] = None) -> None:
    """The pipeline itself: unified task, timeline, scenes, report.

    Six ordered stages: (1) locate the Sculta engine, (2) run the unified
    task and keep every check, (3) sample the 1 Hz physics timeline,
    (4) render the configured 3D scenes, (5) write the artifacts + the
    provenance manifest, (6) assemble the self-contained HTML report and
    the SHA256SUMS.txt.

    ~RU~
    Сам конвейер: единая задача, шкала времени, сцены, отчёт. Шесть этапов
    по порядку: (1) поиск движка Sculta, (2) единая задача с сохранением
    всех проверок, (3) шкала физики 1 Гц, (4) рендер настроенных 3D-сцен,
    (5) артефакты и манифест провенанса, (6) сборка автономного
    HTML-отчёта и SHA256SUMS.txt.
    """

    # -- [1/6] engine ----------------------------------------------------
    with tele.stage("engine: Sculta locate + version"):
        engine = me.ScultaEngine(project_dir)
        engine_ok = engine.available()
        engine_ver = engine.version() if engine_ok else \
            "scripts-only (движок не найден / engine binary not found)"
    print(theme.section_header("◈", "Движок Sculta", "engine status"))
    print(f"  {engine_ver}")
    tele.log_event("engine_status", version=engine_ver, ok=engine_ok)
    summary["engine"] = engine_ver

    # -- [2/6] unified task ----------------------------------------------
    print(theme.section_header("▶", "Единая задача: вся проверка мастер-уравнения",
                               "unified task"))
    prof = apply_scaling(config)
    k = me.ControlVector()
    # reynolds actually drives the engines now: nu = 1/Re (master equation).
    # Computed BEFORE the timeline stage: the timeline meta records it too.
    reynolds = float(prof.get("reynolds"))
    nu_eff = effective_nu(reynolds)
    unified = _unified_full(project_dir / "data", prof, k, tele)
    (run_dir / "data" / "unified_task_report.json").write_text(
        json.dumps(unified, indent=1, ensure_ascii=False, default=str),
        encoding="utf-8")
    summary["unified_all_ok"] = unified["all_ok"]

    # -- [3/6] physics timeline ------------------------------------------
    print(theme.section_header("∿", "Физическая шкала 1 Гц",
                               "per-second physics timeline"))
    p = me.CorkscrewParams()
    cfg_si = prof.si_config(me.SiConfig())
    total_t = config.timeline_seconds
    bar_holder: Dict[str, Any] = {}

    def tprog(done: int, total: int) -> None:
        bar = bar_holder.get("bar")
        if bar is None:
            from .ui import ProgressBar
            bar = ProgressBar(total, label=f"шкала t=0..{total} с (1 Гц)")
            bar_holder["bar"] = bar
        bar.update(done)

    rows = physics_timeline(p, cfg_si, seconds=total_t, progress=tprog)
    bar = bar_holder.get("bar")
    if bar is not None:
        bar.finish(label="шкала физики / physics timeline")
    tmeta = {"H_m": p.H, "R1_m": p.R1, "R2_m": p.R2, "nu_m2_s": p.nu,
             "reynolds": float(prof.get("reynolds")),
             "nu_engines_m2_s": nu_eff,
             "funnel_threshold": "height-aware LCL ramp (cloud base)",
             "z_top_m": cfg_si.z_top_m, "seconds": total_t,
             "grid": [cfg_si.nr, cfg_si.nz]}
    save_timeline_csv(rows, run_dir / "data" / "physics_timeline.csv")
    save_timeline_json(rows, run_dir / "data" / "physics_timeline.json", meta=tmeta)
    timeline_console_preview(rows)
    tele.bump("timeline_rows", len(rows))
    summary["timeline_rows"] = len(rows)

    # -- [3b/6] independent engine comparison -----------------------------
    print(theme.section_header("\u2699", "Независимые физические движки",
                               "independent physics engines"))
    print(f"  Re = {reynolds:g} -> nu = 1/Re = {nu_eff:.3e} m^2/s "
          f"(движки / engines)")
    with tele.stage("engines: 4 standalone cross-check"):
        engines_payload = run_engine_comparison(
            seconds=min(60, max(10, total_t)), seed=int(seed),
            u_max=cfg_si.u_max_ref, rc0=cfg_si.r0_m, nu=nu_eff,
            quality="high")
    for line in comparison_console_table(engines_payload):
        print(line)
    save_engines_json(engines_payload, run_dir / "data" / "engines_report.json")
    tele.bump("engine_runs", len(engines_payload["engines"]))
    summary["engines"] = [e["engine"] for e in engines_payload["engines"]]

    # -- [4/6] 3D scenes ---------------------------------------------------
    print(theme.section_header("◈", "3D-сцены (Sculta)", "3D scene rendering"))
    scene_metas: List[Dict[str, Any]] = []
    for i, name in enumerate(config.scenes, 1):
        with tele.stage(f"scene: {name}"):
            title_ru, title_en = SCENE_TITLES.get(name, (name, name))
            print(f"  [{i}/{len(config.scenes)}] {title_ru} ({title_en}) ...")
            try:
                meta = scenes_ext.generate_scene_lab(
                    name, p, cfg_si, prof, config.scene_time_s,
                    run_dir / "scenes", config.formats, engine)
            except Exception as exc:  # keep the run alive, log the failure
                meta = {"scene": name, "error": f"{type(exc).__name__}: {exc}"}
                print(theme.failc(f"    ! ошибка сцены / scene error: {meta['error']}"))
            scene_metas.append(meta)
        exp = meta.get("exports", {}) if isinstance(meta, dict) else {}
        for fmt, path in exp.items():
            print(f"    export [{fmt}]: {Path(path).name}")
        if meta.get("engine_error"):
            print(theme.failc("    engine: " + meta["engine_error"]))
        if meta.get("error"):
            tele.log_event("scene_error", scene=name, error=meta["error"])
        else:
            tele.bump("scenes_done")
    (run_dir / "data" / "scene_meta.json").write_text(
        json.dumps(scene_metas, indent=1, ensure_ascii=False, default=str),
        encoding="utf-8")
    summary["scenes"] = [m.get("scene") for m in scene_metas]

    # -- [5/6] artifacts, manifest -----------------------------------------
    (run_dir / "config_used.json").write_text(
        json.dumps({"name": config.name, "title": config.title,
                    "description": config.description,
                    "scaling": config.scaling,
                    "lab": {"timeline_seconds": config.timeline_seconds,
                            "scene_time_s": config.scene_time_s,
                            "scenes": config.scenes,
                            "formats": config.formats,
                            "render_size": config.render_size,
                            "theme": config.theme}},
                   indent=1, ensure_ascii=False), encoding="utf-8")
    write_data_dictionary_csv(run_dir / "data" / "data_dictionary.csv")

    # -- sparkline summary (the last lines that go into the log) ------------
    print(theme.section_header("∿", "Сводка прогона", "run summary"))
    for line in _sparkline_summary(rows):
        print(line)

    tele.log_event("run_done", report=str(run_dir / "index.html"))
    tele.stop()  # freeze telemetry now so its sha256 in the manifest is stable
    tele.save(run_dir / "data" / "telemetry.json")
    tee.close()  # the log is final; later prints go to the console only

    summary.update({
        "run_dir": str(run_dir), "report": str(run_dir / "index.html"),
        "duration_s": round(time.time() - started, 2),
        "all_ok": unified["all_ok"],
        "counts": unified["counts"],
        "ef_final": rows[-1].get("ef_label", "n/a") if rows else "n/a",
        "u_max_ms": rows[-1].get("u_theta_max_ms") if rows else None,
    })
    (run_dir / "data" / "summary.json").write_text(
        json.dumps(summary, indent=1, ensure_ascii=False, default=str),
        encoding="utf-8")

    fingerprint = sha256_text(
        (run_dir / "config_used.json").read_text(encoding="utf-8"))
    manifest = build_manifest(
        run_dir=run_dir, summary=summary, seed=int(seed),
        tor_lab_version=LAB_VERSION, config_name=config.name,
        config_fingerprint=fingerprint,
        extra={"log_lines": len(tee.text().splitlines())})
    write_manifest(run_dir, manifest)
    summary["n_files"] = manifest["n_files"]

    # -- [6/6] report (embeds the FULL manifest with per-file SHA-256) ------
    with tele.stage("report: HTML assembly"):
        notes = {
            "config_used.json": "конфигурация этого прогона / exact run config",
            "data/unified_task_report.json": "все проверки единой задачи / all unified checks",
            "data/physics_timeline.csv": "сырая физика, строка в секунду / raw 1 Hz physics (CSV)",
            "data/physics_timeline.json": "сырая физика, JSON / raw 1 Hz physics (JSON)",
            "data/engines_report.json": "сравнение 4 независимых движков / 4-engine cross-check",
            "data/telemetry.json": "телеметрия выполнения 1 Гц + события / run telemetry",
            "data/scene_meta.json": "метаданные сцен Sculta / scene metadata",
            "data/summary.json": "краткая сводка / short summary",
            "data/data_dictionary.csv": "словарь колонок шкалы / column dictionary",
            "logs/run.log": "полный лог запуска с метками времени / full timed log",
        }
        files: List[Dict[str, Any]] = []
        for mf in manifest["files"]:
            files.append({"path": mf["path"], "size": mf["size"],
                          "sha256": mf["sha256"],
                          "note": notes.get(mf["path"],
                                            "сцена Sculta / Sculta scene export")})
        print(theme.section_header("✦", "HTML-отчёт (автономный, сжатый)",
                                   "self-contained gzipped report"))
        data = gather_report_data(
            run_label=run_label, run_dir=run_dir, config=config,
            started=started, finished=time.time(), unified=unified,
            timeline_rows=rows, timeline_meta=tmeta,
            telemetry_dict=tele.to_dict(), scene_metas=scene_metas,
            log_text=tee.text(), files=files,
            engine_version=engine_ver, seed=int(seed),
            lab_version=LAB_VERSION, manifest=manifest,
            data_dictionary=_data_dictionary_payload(),
            sweep=sweep_result, engines=engines_payload)
        html = build_report_html(data)
        report_path = run_dir / "index.html"
        report_path.write_text(html, encoding="utf-8")
    print(f"  отчёт: {report_path} ({report_path.stat().st_size / 1e6:.2f} MB)")

    # checksums LAST so SHA256SUMS.txt covers index.html and manifest.json too
    write_sha256_sums(run_dir)


def _sparkline_summary(rows: List[Dict[str, Any]]) -> List[str]:
    """Compact visual summary of the run (sparklines + EF class).

    ~RU~
    Компактная визуальная сводка прогона (спарклайны + класс EF).
    """
    out: List[str] = []
    if not rows:
        return [sparkline.series_summary("шкала пуста / empty timeline", [])]
    for key, title, unit, f in (
            ("envelope_r_50_m", "воронка R_env(50%H)", "м", "{:.1f}"),
            ("core_radius_diffusion_m", "диффузия ядра R_c(t)", "м", "{:.3f}"),
            ("u_theta_max_ms", "пиковый ветер u_max", "м/с", "{:.2f}"),
            ("delta_p_min_pa", "дефицит давления Дp_min", "Па", "{:.1f}")):
        vals = column_values(rows, key)
        out.append(sparkline.series_summary(title, vals, unit, fmt=f))
    ef = rows[-1].get("ef_label", "n/a")
    out.append(sparkline.series_summary("класс EF (финал)",
                                        [rows[-1].get("u_theta_max_ms", 0.0)],
                                        "", fmt="{:.2f}") + f" -> {ef}")
    return out


def _data_dictionary_payload() -> List[Dict[str, str]]:
    """Return the timeline column dictionary for the report payload.

    ~RU~
    Вернуть словарь колонок шкалы для полезной нагрузки отчёта.
    """
    from .diagnostics import TIMELINE_COLUMN_DOCS
    return TIMELINE_COLUMN_DOCS


def _finalize(run_dir: Path, summary: Dict[str, Any], config: LabConfig,
              seed: int, log_text: str) -> None:
    """Finalize a partial/interrupted run: dictionary, summary, manifest, sums.

    ~RU~
    Финализировать частичный/прерванный прогон: словарь данных, сводка,
    манифест, контрольные суммы.
    """
    write_data_dictionary_csv(run_dir / "data" / "data_dictionary.csv")
    (run_dir / "data" / "summary.json").write_text(
        json.dumps(summary, indent=1, ensure_ascii=False, default=str),
        encoding="utf-8")
    fingerprint = ""
    try:
        cfg_text = (run_dir / "config_used.json").read_text(encoding="utf-8")
        fingerprint = sha256_text(cfg_text)
    except OSError:
        pass
    manifest = build_manifest(
        run_dir=run_dir, summary=summary, seed=int(seed),
        tor_lab_version=LAB_VERSION, config_name=config.name,
        config_fingerprint=fingerprint,
        extra={"log_lines": len(log_text.splitlines()) if log_text else 0})
    write_manifest(run_dir, manifest)
    write_sha256_sums(run_dir)
    summary["n_files"] = manifest["n_files"]
