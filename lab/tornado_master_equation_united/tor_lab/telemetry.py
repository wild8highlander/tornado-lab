# -*- coding: utf-8 -*-
"""Run telemetry for Tor - LAB: two raw data streams, both at 1 Hz.

1. Wall-clock telemetry -- a background sampler thread records every second
   of real time: the active stage, RSS memory, process CPU time and progress
   counters. Saved as ``data/telemetry.json``.
2. Physics timeline -- the solved state of the tornado sampled every
   *simulated* second t = 0..T: core diffusion, funnel radii, helix phase,
   precession angle, Kelvin wave and pumping. Saved as
   ``data/physics_timeline.csv`` + ``data/physics_timeline.json``.

No third-party dependencies: /proc is read on Linux, resource.getrusage is
the fallback; on Windows the memory column is filled with a best-effort 0.

~RU~
Телеметрия прогона Tor - LAB: два потока сырых данных, оба по 1 Гц.
1. Телеметрия реального времени -- фоновый поток-сэмплер каждую секунду
   стены пишет активный этап, RSS-память, процессорное время и счётчики
   прогресса. Сохраняется в ``data/telemetry.json``.
2. Физическая шкала -- решённое состояние торнадо каждую *модельную*
   секунду t = 0..T: диффузия ядра, радиусы воронки, фаза спирали, угол
   прецессии, Кельвиновская волна и накачка. Сохраняется в
   ``data/physics_timeline.csv`` + ``data/physics_timeline.json``.

Сторонних зависимостей нет: в Linux читается /proc, резерв --
resource.getrusage; в Windows колонка памяти заполняется нулём.
"""
from __future__ import annotations

import csv
import json
import math
import os
import threading
import time
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional

from . import theme
from .diagnostics import (EXTENDED_COLUMNS,  # noqa: F401 re-export
                          extend_timeline_row, si_condensation_funnel_height_aware)

# ---------------------------------------------------------------------------
# 1. Wall-clock telemetry
# ---------------------------------------------------------------------------


def _rss_mb() -> float:
    """Resident set size of the process in MB (0.0 when unavailable).

    ~RU~
    Резидентная память процесса в МБ (0.0, если недоступно).
    """
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmRSS:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    try:
        import resource
        return float(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss) / 1024.0
    except Exception:
        return 0.0


def _cpu_seconds() -> float:
    """Total process CPU time (user + system) in seconds.

    ~RU~
    Суммарное процессорное время процесса (user + system) в секундах.
    """
    try:
        return float(os.times()[0] + os.times()[2])
    except Exception:
        return 0.0


class Telemetry:
    """Event log + 1 Hz background sampler for one lab run.

    Stages are timed through :meth:`stage` context managers, counters via
    :meth:`bump`, arbitrary events via :meth:`log_event`; the sampler
    thread stores one sample per wall-clock second. :meth:`to_dict` is the
    exact JSON structure saved to ``data/telemetry.json`` and rendered by
    the report (Gantt of stages + RSS/CPU chart).

    ~RU~
    Журнал событий + фоновый сэмплер 1 Гц для одного прогона. Этапы
    замеряются контекстными менеджерами :meth:`stage`, счётчики -- через
    :meth:`bump`, произвольные события -- через :meth:`log_event`; поток-
    сэмплер хранит по одному сэмплу в секунду стены. :meth:`to_dict` --
    та самая JSON-структура, что сохраняется в ``data/telemetry.json`` и
    рисуется отчётом (Gantt этапов + график RSS/CPU).
    """

    SAMPLE_PERIOD_S = 1.0

    def __init__(self, *, run_label: str = "", config_name: str = "") -> None:
        self.t0 = time.time()
        self.run_label = run_label
        self.config_name = config_name
        self.events: List[Dict[str, Any]] = []
        self.samples: List[Dict[str, Any]] = []
        self.counters: Dict[str, int] = {}
        self._stage = "init"
        self._stage_t0 = self.t0
        self._lock = threading.Lock()
        self._stop = threading.Event()
        self._thread: Optional[threading.Thread] = None
        self._stopped = False
        self.log_event("run_start", note=f"config={config_name}")

    # -- stages -------------------------------------------------------------
    def set_stage(self, stage: str) -> None:
        """Close the previous stage and open a new one (both as events).

        ~RU~
        Закрыть предыдущий этап и открыть новый (оба -- как события).
        """
        with self._lock:
            now = time.time()
            self.events.append({"t": round(now - self.t0, 3),
                                "event": "stage_done",
                                "stage": self._stage,
                                "duration_s": round(now - self._stage_t0, 3)})
            self._stage = stage
            self._stage_t0 = now
            self.events.append({"t": round(now - self.t0, 3),
                                "event": "stage_start", "stage": stage})

    def stage(self, stage: str):
        """Context manager that times one pipeline stage.

        Usage: ``with tele.stage("scene: full"): ...`` -- a stage_start /
        stage_done (or stage_error) pair lands in the event log.

        ~RU~
        Контекстный менеджер, замеряющий один этап конвейера. Использование:
        ``with tele.stage("scene: full"): ...`` -- пара stage_start /
        stage_done (или stage_error) попадает в журнал событий.
        """
        return _StageCtx(self, stage)

    def log_event(self, event: str, **fields: Any) -> None:
        """Append one event with its wall-clock offset and extra fields.

        ~RU~
        Добавить событие со смещением по времени стены и доп. полями.
        """
        with self._lock:
            rec = {"t": round(time.time() - self.t0, 3), "event": event}
            rec.update(fields)
            self.events.append(rec)

    def bump(self, counter: str, by: int = 1) -> None:
        """Increment a named progress counter (rendered as n_<name> samples).

        ~RU~
        Увеличить именованный счётчик прогресса (в сэмплах он идёт как
        n_<имя>).
        """
        with self._lock:
            self.counters[counter] = self.counters.get(counter, 0) + by

    # -- sampler ------------------------------------------------------------
    def start(self) -> None:
        """Start the background 1 Hz sampler thread.

        ~RU~
        Запустить фоновый поток сэмплера 1 Гц.
        """
        self._thread = threading.Thread(target=self._loop, daemon=True)
        self._thread.start()

    def stop(self) -> None:
        """Stop the sampler and take the final sample (idempotent).

        ~RU~
        Остановить сэмплер и взять финальный сэмпл (идемпотентно).
        """
        if self._stopped:
            return
        self._stopped = True
        self._stop.set()
        if self._thread is not None:
            self._thread.join(timeout=2.0)
        self._sample(final=True)

    def _loop(self) -> None:
        """Sampler thread loop: one sample per period until stopped.

        ~RU~
        Цикл потока-сэмплера: один сэмпл за период до остановки.
        """
        while not self._stop.wait(self.SAMPLE_PERIOD_S):
            self._sample()

    def _sample(self, final: bool = False) -> None:
        """Take one sample: wall offset, stage, RSS, CPU time and counters.

        ~RU~
        Взять один сэмпл: смещение стены, этап, RSS, время CPU и счётчики.
        """
        with self._lock:
            rec: Dict[str, Any] = {
                "t_wall_s": round(time.time() - self.t0, 3),
                "stage": self._stage,
                "rss_mb": round(_rss_mb(), 1),
                "cpu_process_s": round(_cpu_seconds(), 3),
                "cpu_frac": round((_cpu_seconds()) / max(time.time() - self.t0, 1e-6), 3),
            }
            rec.update({f"n_{k}": v for k, v in self.counters.items()})
            self.samples.append(rec)
        if final:
            with self._lock:
                now = time.time()
                self.events.append({"t": round(now - self.t0, 3),
                                    "event": "stage_done",
                                    "stage": self._stage,
                                    "duration_s": round(now - self._stage_t0, 3)})

    # -- export -------------------------------------------------------------
    def _stages(self) -> List[Dict[str, Any]]:
        """Stage timeline for the report Gantt (pairs of start/done events).

        ~RU~
        Шкала этапов для Gantt-диаграммы отчёта (пары событий start/done).
        """
        stages: List[Dict[str, Any]] = []
        opened: Optional[Dict[str, Any]] = None
        for e in self.events:
            ev = e.get("event")
            if ev == "stage_start":
                opened = {"name": e.get("stage", "?"), "t_start": e.get("t", 0.0)}
            elif ev == "stage_done" and opened is not None:
                if opened["name"] == "idle":
                    opened = None
                    continue
                opened["dur"] = round(e.get("duration_s",
                                            e.get("t", 0.0) - opened["t_start"]), 3)
                stages.append(opened)
                opened = None
        if opened is not None and opened["name"] != "idle":
            opened["dur"] = round(time.time() - self.t0 - opened["t_start"], 3)
            stages.append(opened)
        return stages

    def to_dict(self) -> Dict[str, Any]:
        """Full telemetry snapshot: counters, stages, events, 1 Hz samples.

        ~RU~
        Полный снимок телеметрии: счётчики, этапы, события, сэмплы 1 Гц.
        """
        with self._lock:
            return {
                "run_label": self.run_label,
                "config": self.config_name,
                "started": time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime(self.t0)),
                "total_wall_s": round(time.time() - self.t0, 3),
                "sample_period_s": self.SAMPLE_PERIOD_S,
                "counters": dict(self.counters),
                "stages": self._stages(),
                "events": list(self.events),
                "samples_1hz": list(self.samples),
            }

    def save(self, path: Path) -> Path:
        """Write the telemetry JSON (creating parent folders as needed).

        ~RU~
        Записать JSON телеметрии (создавая родительские папки при
        надобности).
        """
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(self.to_dict(), indent=1, ensure_ascii=False),
                        encoding="utf-8")
        return path


class _StageCtx:
    """Context manager pairing stage_start / stage_done (or stage_error).

    ~RU~
    Контекстный менеджер, ставящий в пару события stage_start /
    stage_done (или stage_error при исключении).
    """

    def __init__(self, tele: Telemetry, stage: str) -> None:
        self.tele = tele
        self.stage = stage

    def __enter__(self) -> Telemetry:
        self.tele.set_stage(self.stage)
        return self.tele

    def __exit__(self, exc_type, exc, tb) -> None:
        if exc_type is not None:
            self.tele.log_event("stage_error", stage=self.stage,
                                error=f"{exc_type.__name__}: {exc}")
        self.tele.set_stage("idle")


# ---------------------------------------------------------------------------
# 2. Physics timeline: the solved state sampled every simulated second
# ---------------------------------------------------------------------------

TIMELINE_Z_FRACTIONS = (0.05, 0.25, 0.50, 0.75, 0.95)


def physics_timeline_row(t: float, p, cfg, si_cache: Dict[str, Any]) -> Dict[str, Any]:
    """One per-second snapshot of the solved physics (closed forms only).

    Composes the letters W (precession), H (helix phase and lateral offset),
    K (Kelvin bending wave), T2 (envelope radii at five heights), the SI
    condensation funnel and core, the exact NS core diffusion and the axial
    pumping into one flat dict.

    ~RU~
    Один покадровый снимок решённой физики за секунду (только закрытые
    формы). Собирает в один плоский словарь буквы W (прецессия), H (фаза
    спирали и боковое смещение), K (Кельвиновская волна), T2 (радиусы
    огибающей на пяти высотах), SI-воронку и ядро, точную диффузию ядра НС
    и осевую накачку.
    """
    import master_equation as me

    row: Dict[str, Any] = {"t_s": int(t) if float(t).is_integer() else round(float(t), 3)}

    # letter W: precession phase of the tilted axis about the vertical
    omega_p = me.precession_omega(p)
    row["precession_omega_rad_s"] = round(omega_p, 6)
    row["precession_phase_rad"] = round((omega_p * t) % (2.0 * math.pi), 6)

    # letter H: helix phase and lateral axis offset at mid-height
    z_mid = 0.5 * p.H
    chi = float(me.chirality(z_mid, p))
    row["chirality_mid"] = round(chi, 6)
    x2, y2, _ = me.screw_axis(z_mid, t, p)
    row["axis_offset_mid_m"] = round(math.hypot(float(x2), float(y2)), 4)
    row["helix_phase_mid_rad"] = round(float(me.helix_phase(z_mid, t, p)) % (2.0 * math.pi), 6)

    # letter K: bending Kelvin wave at mid-height
    eta = p.A_snake * float(me.straight_axis_offset(z_mid, p)) * \
        math.sin(me.helix_wavenumber(p) * z_mid - me.flexural_wave_frequency(p) * t)
    row["kelvin_eta_mid_m"] = round(eta, 4)
    row["kelvin_omega_rad_s"] = round(me.flexural_wave_frequency(p), 6)

    # letter T2: envelope radii at fixed height fractions (viscous growth with t)
    for frac in TIMELINE_Z_FRACTIONS:
        zz = frac * p.H
        r_env = float(me.envelope_straight(zz, p, t=t))
        row[f"envelope_r_{int(frac * 100):02d}_m"] = round(r_env, 4)

    # SI balanced branch: condensation funnel and core (interpolated in z)
    r_fun = si_cache["r_funnel"]
    r_core = si_cache["r_core"]
    for frac in TIMELINE_Z_FRACTIONS:
        z_val = frac * cfg.z_top_m
        row[f"funnel_r_{int(frac * 100):02d}_m"] = round(float(
            si_cache["interp"](z_val, r_fun)), 4)
    row["si_rc_ground_m"] = round(float(r_core[0]), 3)
    row["si_rc_top_m"] = round(float(r_core[-1]), 3)

    # exact NS core diffusion: R_c^2(t) = R_c0^2 + 4 nu t
    row["core_radius_diffusion_m"] = round(me.core_radius(p.R2 * 0.5, p.nu, t), 4)

    # axial pumping at mid-height (chiral conversion of azimuthal speed)
    row["pumping_w_mid_ms"] = round(float(me.pumping_velocity(z_mid, p, t)), 4)

    # peak tangential wind and axis vorticity (steady balanced state)
    row["u_theta_max_ms"] = round(float(si_cache["u_theta_max"]), 4)
    row["zeta_axis_ground_1_s"] = round(float(si_cache["zeta_axis_ground"]), 4)
    return row


def physics_timeline(p, cfg, *, seconds: int = 120,
                     progress: Optional[Callable[[int, int], None]] = None
                     ) -> List[Dict[str, Any]]:
    """Sample the solved tornado once per simulated second, t = 0..seconds.

    The SI profiles are computed once on a 257-point z-grid and reused for
    every second; ``progress(done, total)`` is called each second so the
    menu can show a live bar. The condensation funnel uses the height-aware
    LCL threshold (user-approved shell parameterization): without the
    cloud-base ramp the visible funnel died near ~300 m and never reached
    the 1200 m cloud base.

    ~RU~
    Просэмплировать решённый торнадо раз в модельную секунду,
    t = 0..seconds. SI-профили считаются один раз на сетке из 257 точек
    по z и переиспользуются; ``progress(done, total)`` вызывается каждую
    секунду, чтобы меню показывало живой прогресс-бар. Конденсационная
    воронка использует высотозависимый порог LCL (решение по лаборатории):
    без спада порога видимая воронка обрывалась у ~300 м и не доходила
    до облачной базы на 1200 м.
    """
    import numpy as np
    import master_equation as me

    z_arr = np.linspace(0.0, cfg.z_top_m, 257)
    r_funnel = si_condensation_funnel_height_aware(z_arr, cfg)
    r_core = me.si_r_c_profile(z_arr, cfg)
    u_theta_max = float(me.si_u_max_profile(np.array([0.0]), cfg)[0])
    zeta_axis_ground = float(me.si_zeta_axis_exact(np.array([0.0]), cfg)[0])

    def interp(z_val: float, values) -> float:
        idx = int(min(max(z_val / cfg.z_top_m, 0.0), 1.0) * (len(z_arr) - 1))
        return float(values[idx])

    cache = {"z_arr": z_arr, "r_funnel": r_funnel, "r_core": r_core,
             "interp": interp, "u_theta_max": u_theta_max,
             "zeta_axis_ground": zeta_axis_ground}

    rows: List[Dict[str, Any]] = []
    for t in range(0, int(seconds) + 1):
        row = physics_timeline_row(float(t), p, cfg, cache)
        rows.append(extend_timeline_row(row, p, cfg))
        if progress is not None:
            progress(t, int(seconds))
    return rows


TIMELINE_COLUMNS = [
    "t_s",
    "precession_omega_rad_s", "precession_phase_rad",
    "chirality_mid", "axis_offset_mid_m", "helix_phase_mid_rad",
    "kelvin_eta_mid_m", "kelvin_omega_rad_s",
    "envelope_r_05_m", "envelope_r_25_m", "envelope_r_50_m",
    "envelope_r_75_m", "envelope_r_95_m",
    "funnel_r_05_m", "funnel_r_25_m", "funnel_r_50_m",
    "funnel_r_75_m", "funnel_r_95_m",
    "si_rc_ground_m", "si_rc_top_m",
    "core_radius_diffusion_m", "pumping_w_mid_ms",
    "u_theta_max_ms", "zeta_axis_ground_1_s",
] + EXTENDED_COLUMNS


def save_timeline_csv(rows: List[Dict[str, Any]], path: Path) -> Path:
    """Write the timeline as CSV with the fixed column order.

    ~RU~
    Записать шкалу времени в CSV с фиксированным порядком колонок.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=TIMELINE_COLUMNS)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in TIMELINE_COLUMNS})
    return path


def save_timeline_json(rows: List[Dict[str, Any]], path: Path, *,
                       meta: Optional[Dict[str, Any]] = None) -> Path:
    """Write the timeline as a self-describing JSON (columns + meta + rows).

    ~RU~
    Записать шкалу времени в самодокументируемый JSON (колонки + мета +
    строки).
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = {"description": "raw per-second state of the solved tornado "
                              "(closed forms of the master equation, 1 Hz)",
               "columns": TIMELINE_COLUMNS, "n_rows": len(rows),
               "meta": meta or {}, "rows": rows}
    path.write_text(json.dumps(payload, indent=1, ensure_ascii=False),
                    encoding="utf-8")
    return path


def timeline_console_preview(rows: List[Dict[str, Any]]) -> None:
    """A small themed table: every 10th second of the timeline.

    ~RU~
    Небольшая тематическая таблица: каждая десятая секунда шкалы.
    """
    accent, mut = theme.accent, theme.muted
    print(accent("  t,s   R_env(50%),м  R_fun(50%),м  Rc.диф,м   w_mid,м/с  "
                 "eta_K,м   Дp_min,Па   EF"))
    for row in rows:
        if row["t_s"] % 10 == 0:
            print(f"  {row['t_s']:>4}   {row['envelope_r_50_m']:>10.2f}   "
                  f"{row['funnel_r_50_m']:>11.2f}   "
                  f"{row['core_radius_diffusion_m']:>7.3f}   "
                  f"{row['pumping_w_mid_ms']:>8.3f}  "
                  f"{row['kelvin_eta_mid_m']:>7.3f}  "
                  f"{row['delta_p_min_pa']:>9.1f}  "
                  f"{row['ef_label']:>5}")
    print(mut(f"  всего строк / rows total: {len(rows)} (каждую секунду / every second); "
              f"колонок / columns: {len(TIMELINE_COLUMNS)}"))


def column_values(rows: List[Dict[str, Any]], key: str) -> List[float]:
    """Extract one numeric column of the timeline (for sparklines).

    ~RU~
    Извлечь одну числовую колонку шкалы (для спарклайнов).
    """
    return [float(r[key]) for r in rows if key in r
            and isinstance(r[key], (int, float))]
