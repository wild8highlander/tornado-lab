# -*- coding: utf-8 -*-
"""Parameter sensitivity sweep for Tor - LAB.

A sweep scans ONE knob over a list of values and reports how the closed-form
solution metrics respond: core radius r_c(0), peak tangential wind u_max,
axis vorticity, the SI condensation funnel size and the sweep runtime itself.
This is a *parametric scan of the closed-form profiles* -- it does not
re-run the whole unified task (that is what run_full is for), so even a wide
sweep costs seconds, not minutes.

Two families of knobs are allowed:

* physics knobs of the SI solver (applied directly to the SiConfig):
  ``r0_m, alpha_c, z_top_m, u_max_ref, delta_lcl_pa, w_up_peak_ms`` -- these
  genuinely bend the closed-form solution curves;
* solver/numerics knobs of the ScalingProfile registry:
  ``si_radius_m, si_grid_nr, si_grid_nz, reynolds``. The SI knobs reshape the
  grid the closed forms are sampled on; ``reynolds`` enters the closed-form
  core-diffusion law ``R_c^2 = R_c0^2 + 4 nu t`` through ``nu = 1/Re`` -- the
  sweep reports the diffused core radius ``r_c(600 s)`` so the Re response is
  measurable.

~RU~
Сканирование чувствительности параметров Tor - LAB. Скан ведёт ОДНУ ручку
по списку значений и показывает отклик метрик закрытых решений: радиус
ядра r_c(0), диффундирующий радиус ядра r_c(600 с), пиковая тангенциальная
скорость u_max, завихренность на оси,
размер SI-воронки и само время скана. Это *параметрический скан закрытых
профилей* -- полный прогон он не повторяет (для этого есть run_full),
поэтому даже широкий скан стоит секунды, а не минуты.

Допускаются два семейства ручек:

* физические ручки SI-солвера (применяются прямо к SiConfig):
  ``r0_m, alpha_c, z_top_m, u_max_ref, delta_lcl_pa, w_up_peak_ms`` -- они
  по-настоящему гнут кривые закрытых решений;
* решательные/численные ручки реестра ScalingProfile:
  ``si_radius_m, si_grid_nr, si_grid_nz, reynolds``. SI-ручки меняют сетку,
  на которой дискретизируются закрытые формы; ``reynolds`` входит в
  закрытую форму диффузии ядра ``R_c^2 = R_c0^2 + 4 nu t`` через
  ``nu = 1/Re`` -- скан показывает диффундирующий радиус ``r_c(600 с)``,
  поэтому отклик на Re измерим.
"""
from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np

import master_equation as me
from .errors import ConfigError

# physics knobs first (they change the closed forms), numerics after
PHYSICS_KNOBS = ("r0_m", "alpha_c", "z_top_m", "u_max_ref",
                 "delta_lcl_pa", "w_up_peak_ms")
NUMERICS_KNOBS = ("si_radius_m", "si_grid_nr", "si_grid_nz", "reynolds")
SWEEP_KNOBS = PHYSICS_KNOBS + NUMERICS_KNOBS
MENU_KNOBS = PHYSICS_KNOBS  # the menu shows the knobs that bend the curves

_KNOB_KIND = {k: float for k in PHYSICS_KNOBS}


def sweep_point_metrics(prof: "me.ScalingProfile",
                        physics_overrides: Optional[Dict[str, float]] = None
                        ) -> Dict[str, float]:
    """Closed-form solution metrics for one point of the sweep.

    ~RU~
    Метрики закрытых решений для одной точки сканирования.
    """
    import dataclasses
    cfg = prof.si_config(me.SiConfig())
    if physics_overrides:
        cfg = dataclasses.replace(cfg, **{
            k: _KNOB_KIND[k](v) for k, v in physics_overrides.items()})
    p = me.CorkscrewParams()
    z = np.array([0.0, 0.5 * cfg.z_top_m, cfg.z_top_m])
    t0 = time.perf_counter()
    rc = me.si_r_c_profile(z, cfg)
    u = me.si_u_max_profile(np.array([0.0]), cfg)
    zeta = me.si_zeta_axis_exact(np.array([0.0]), cfg)
    funnel = me.si_condensation_funnel_radius(
        np.linspace(0.0, cfg.z_top_m, 129), cfg)
    env_top = me.envelope_straight(np.array([p.H]), p, t=0.0)
    # closed-form core-diffusion law with the effective viscosity nu = 1/Re:
    # the one closed form where the Reynolds number is physically present
    nu = 1.0 / max(float(prof.get("reynolds")), 1e-9)
    rc_diffused = me.core_radius(float(rc[0]), nu, 600.0)
    elapsed = time.perf_counter() - t0
    return {
        "rc_ground_m": round(float(rc[0]), 4),
        "rc_diffused_600_m": round(float(rc_diffused), 4),
        "nu_m2_s": round(nu, 8),
        "u_max_ms": round(float(u[0]), 4),
        "zeta_axis_1_s": round(float(zeta[0]), 4),
        "funnel_max_m": round(float(np.max(funnel)), 4),
        "envelope_top_m": round(float(env_top[0]), 4),
        "eval_ms": round(elapsed * 1000.0, 2),
    }


def run_sweep(knob: str, values: List[Any],
              base_overrides: Optional[Dict[str, Any]] = None,
              *, label: str = "") -> Dict[str, Any]:
    """Scan one knob over ``values`` and collect metrics for each point.

    Physics knobs are applied to the SiConfig, numerics knobs to the
    ScalingProfile; an unknown knob raises ``ConfigError``.

    ~RU~
    Просканировать одну ручку по ``values`` и собрать метрики каждой точки.
    Физические ручки применяются к SiConfig, численные -- к ScalingProfile;
    неизвестная ручка даёт ``ConfigError``.
    """
    if knob not in SWEEP_KNOBS:
        raise ConfigError(
            f"sweep допускает / allowed knobs: {', '.join(SWEEP_KNOBS)}; "
            f"получено / got: {knob!r}")
    points: List[Dict[str, Any]] = []
    kind = _KNOB_KIND.get(knob) or me.SCALABLE_FIELDS[knob]["kind"]
    for raw in values:
        try:
            value = kind(raw)
        except (TypeError, ValueError):
            raise ConfigError(f"{knob}: не удалось привести {raw!r} к "
                              f"{kind.__name__}")
        overrides = dict(base_overrides or {})
        physics = {}
        if knob in PHYSICS_KNOBS:
            physics[knob] = value
        else:
            overrides[knob] = value
        prof = me.ScalingProfile(overrides=overrides)
        t0 = time.perf_counter()
        metrics = sweep_point_metrics(prof, physics)
        wall = time.perf_counter() - t0
        points.append({"value": value, "metrics": metrics,
                       "wall_s": round(wall, 3)})
    return {
        "kind": "tor_lab_parameter_sweep",
        "knob": knob,
        "family": "physics" if knob in PHYSICS_KNOBS else "numerics",
        "label": label or f"sweep {knob}",
        "allowed": list(SWEEP_KNOBS),
        "n_points": len(points),
        "points": points,
        "note": "closed-form parametric scan of the solver profiles; "
                "не полный прогон / not a full unified-task run",
    }


def console_table(result: Dict[str, Any]) -> List[str]:
    """Themed console lines summarizing a sweep result.

    ~RU~
    Тематические строки консоли со сводкой результата сканирования.
    """
    from . import theme
    lines = [theme.section_header("⇗", f"Сканирование: {result['knob']}",
                                  f"sweep: {result['knob']} ({result['family']})")]
    pts = result["points"]
    lines.append(theme.muted(
        "  значение/value   r_c(0),м  r_c(600),м   u_max,м/с   zeta,1/с   "
        "воронка,м   огибающая,м   мс/точка"))
    for pt in pts:
        m = pt["metrics"]
        lines.append(
            f"  {pt['value']!r:>14}  {m['rc_ground_m']:>8.3f}  "
            f"{m['rc_diffused_600_m']:>9.3f}  "
            f"{m['u_max_ms']:>9.3f}  {m['zeta_axis_1_s']:>9.3f}  "
            f"{m['funnel_max_m']:>9.3f}  {m['envelope_top_m']:>11.3f}  "
            f"{m['eval_ms']:>8.1f}")
    lines.append(theme.muted(f"  точек / points: {len(pts)}; "
                             f"примечание: {result['note']}"))
    return lines


def save_sweep(result: Dict[str, Any], path: Path) -> Path:
    """Save the sweep result as JSON (creating parent folders as needed).

    ~RU~
    Сохранить результат сканирования в JSON (создавая родительские папки).
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(result, indent=1, ensure_ascii=False),
                    encoding="utf-8")
    return path
