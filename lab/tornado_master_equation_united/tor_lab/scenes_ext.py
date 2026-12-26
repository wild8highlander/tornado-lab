# -*- coding: utf-8 -*-
"""Storm Cinematic scene: physics-decorated tornado for Tor - LAB.

The scene is still generated **from the solver output** like every other
scene of the lab (envelope letter T2, SI condensation funnel, corkscrew
axis A2(z,t)) -- and additionally carries physics-decorated storm elements:

  * lightning bolts  -- jagged cloud-to-ground tubes; their azimuths are
    hashed deterministically, the count scales with ``debris_rings``;
  * wall cloud       -- a wide low disc under the cloud base (mesocyclone
    base, radius from the envelope top letter T2);
  * dust vortices    -- small tilted rings in the surface layer, diameter
    scaled by the SI core radius r_c(0) and the design peak wind;
  * rain curtain     -- a translucent cylinder shell at the wall-cloud edge.

Every decoration is annotated in the scene metadata with the physical
quantity it represents, and the HTML report shows those annotations. The
Storm theme drives all material colors. The builder registers itself into
``master_equation.SCENE_BUILDERS`` at import time -- the physics core file
stays untouched.

~RU~
Сцена Storm Cinematic: торнадо с физическими декорациями для Tor - LAB.
Сцена по-прежнему строится **из вывода решателя**, как и все остальные
сцены лаборатории (огибающая буквы T2, SI-воронка конденсации, ось
A2(z,t)) -- и дополнительно несёт штормовые элементы, привязанные к физике:

  * молнии -- рваные облако-земные трубки; азимуты хешируются
    детерминированно, количество растёт с ``debris_rings``;
  * стеновое облако -- широкий низкий диск под облачной базой (основание
    мезоциклона, радиус из вершины огибающей T2);
  * пыльные вихри -- небольшие наклонные кольца приземного слоя, диаметр
    масштабируется радиусом ядра SI r_c(0) и расчётным пиковым ветром;
  * дождевая завеса -- полупрозрачный цилиндрический экран на краю
    стенового облака.

Каждая декорация аннотирована в метаданных сцены физической величиной,
которую она представляет, и HTML-отчёт показывает эти аннотации. Все цвета
материалов задаёт тема Storm. Построитель регистрируется в
``master_equation.SCENE_BUILDERS`` при импорте -- файл физического ядра
остаётся нетронутым.
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

import master_equation as me
from master_equation import ScultaEngine, ScultaEngineError
from . import theme as lab_theme
from .diagnostics import si_condensation_funnel_height_aware


def si_funnel_profile_height_aware(cfg: "me.SiConfig", n: int
                                   ) -> List[Tuple[float, float]]:
    """SI condensation-funnel revolve profile with the height-aware threshold.

    Shell-owned scenes (storm_cinematic) use the user-approved height-aware
    LCL ramp, so the visible funnel reaches the cloud base; the frozen core
    builders keep the constant threshold of master_equation.py.

    ~RU~
    Профиль революции SI-воронки с высотозависимым порогом. Сцены,
    принадлежащие оболочке (storm_cinematic), используют одобренный
    высотной спад порога LCL, поэтому видимая воронка достигает облачной
    базы; замороженные билдеры ядра сохраняют константный порог.
    """
    z_1d = np.linspace(0.0, cfg.z_top_m, max(int(n), 8))
    r_f = si_condensation_funnel_height_aware(z_1d, cfg)
    solid = r_f > 0.0
    if not bool(np.any(solid)):
        return []
    idx = np.flatnonzero(solid)
    z_s, r_s = z_1d[idx], r_f[idx]
    pts = [(0.0, float(z_s[0]))]
    pts += [(float(r), float(z)) for r, z in zip(r_s, z_s)]
    pts.append((0.0, float(z_s[-1])))
    return pts


def _bolt_points(z_top: float, ground: float, azimuth: float,
                 base_xy: Tuple[float, float], *,
                 jitter_amp: float, n_seg: int = 18
                 ) -> List[Tuple[float, float, float]]:
    """Jagged lightning path from the cloud base down to the ground.

    The jitter is a deterministic function of the azimuth and the segment
    index (no RNG), so reruns stay byte-identical.

    ~RU~
    Рваная траектория молнии от облачной базы до земли. Дрожь --
    детерминированная функция азимута и номера сегмента (без ГСЧ), поэтому
    повторные запуски байт-в-байт совпадают.
    """
    pts: List[Tuple[float, float, float]] = []
    r0_x, r0_y = base_xy
    for i in range(n_seg + 1):
        f = i / n_seg
        z = z_top + (ground - z_top) * f
        # deterministic pseudo-random jitter (no RNG: byte-identical reruns)
        wob = math.sin(azimuth * 7.13 + f * 9.7) + math.sin(azimuth * 3.7 - f * 4.3)
        drift = jitter_amp * wob * math.sin(math.pi * f)
        x = r0_x + math.cos(azimuth) * (f * (8.0 + 2.0 * abs(wob))) + drift * math.cos(azimuth + math.pi / 2)
        y = r0_y + math.sin(azimuth) * (f * (8.0 + 2.0 * abs(wob))) + drift * math.sin(azimuth + math.pi / 2)
        pts.append((float(x), float(y), float(z)))
    return pts


def _tilted_ring(center: Tuple[float, float, float], radius: float,
                 tilt_x: float, tilt_y: float,
                 n: int = 28) -> List[Tuple[float, float, float]]:
    """Points of a small tilted circle -- a surface-layer eddy ring.

    The loop is left open by exactly one angular step: a duplicated closing
    point would create a zero-length tube segment, which the Sculta sweep
    rejects (miter self-intersection).

    ~RU~
    Точки небольшого наклонного круга -- кольцо-эдди приземного слоя.
    Петля остаётся открытой ровно на один угловой шаг: дублирующая замыкающая
    точка дала бы сегмент нулевой длины, который sweep Sculta отбраковывает
    (самопересечение митры).
    """
    radius = max(float(radius), 10.0)
    cx, cy, cz = center
    cosx, sinx = math.cos(tilt_x), math.sin(tilt_x)
    cosy, siny = math.cos(tilt_y), math.sin(tilt_y)
    pts: List[Tuple[float, float, float]] = []
    for i in range(n):
        ang = 2.0 * math.pi * i / n
        px = math.cos(ang) * radius
        py = math.sin(ang) * radius
        pz = 0.0
        # rotate about x then y
        y1 = py * cosx - pz * sinx
        z1 = py * sinx + pz * cosx
        x2 = px * cosy + z1 * siny
        z2 = -px * siny + z1 * cosy
        pts.append((cx + x2, cy + y1, max(cz + z2, 1.2)))
    return pts


def scene_script_storm_cinematic(p: "me.CorkscrewParams", cfg: "me.SiConfig",
                                 prof: "me.ScalingProfile", t: float = 0.0
                                 ) -> Tuple[str, Dict[str, Any]]:
    """Full storm scene + lightning, wall cloud, dust vortices and rain.

    Returns the .sculta script text and the metadata dict with the physics
    values of every decorative element (annotated for the report).

    ~RU~
    Полная штормовая сцена + молнии, стеновое облако, пыльные вихри и дождь.
    Возвращает текст .sculta-скрипта и словарь метаданных с физическими
    значениями каждой декорации (аннотированы для отчёта).
    """
    segs = int(prof.get("scene_segs"))
    tube_pts = int(prof.get("tube_points"))
    rings = int(prof.get("debris_rings"))
    colors = lab_theme.get_theme()["scene"]

    r_top = float(me.envelope_straight(np.array([p.H]), p)[0])
    ground_r = max(2400.0, 2.0 * r_top * 4.0)
    rc_ground = float(me.si_r_c_profile(np.array([0.0]), cfg)[0])
    u_max = float(me.si_u_max_profile(np.array([0.0]), cfg)[0])

    L: List[str] = ['units("m")', f'# Tor - LAB storm_cinematic: physics-decorated scene, t = {me._f(t)} s']

    # -- the physics core (same as scene_script_full, storm palette) --------
    L.append(f'ground = box({me._f(2 * ground_r)}, {me._f(2 * ground_r)}, 3, z0=0) '
             f'| mat("ground", color={colors["ground"]})')
    L.append(f'cloud = cyl({me._f(ground_r * 0.55)}, 70, segs={segs}, z0={me._f(p.H)}) '
             f'| mat("cloud", color={colors["cloud"]}, alpha=0.92)')
    prof_pts = me.funnel_envelope_profile(p, tube_pts // 2)
    L.append(f'funnel_env = revolve({me._points_block(prof_pts)}, segs={segs}) '
             f'| mat("funnel", color={colors["funnel"]}, roughness=0.85)')
    funnel_pts = si_funnel_profile_height_aware(cfg, max(tube_pts // 2, 32))
    if funnel_pts:
        L.append(f'funnel_cond = revolve({me._points_block(funnel_pts)}, segs={segs}) '
                 f'| mat("condensation", color={colors["condensation"]}, alpha=0.85)')
    helix = me.corkscrew_tube_points(p, t, tube_pts)
    L.append(f'helix_axis = tube({me._points_block(helix)}, '
             f'r={me._f(max(p.R2 * 0.16, 1.0))}) '
             f'| mat("corkscrew", color={colors["helix"]}, emissive={colors["helix"]})')
    zz_rings = np.linspace(0.15 * p.H, 0.95 * p.H, max(int(rings), 3))
    for i, z_r in enumerate(zz_rings, start=1):
        r_env = float(me.envelope_straight(np.array([z_r]), p)[0])
        L.append(f'debris_{i} = torus({me._f(r_env + 3.0)}, {me._f(max(p.R1 * 0.03, 0.8))}, '
                 f'segs={segs}, at=(0, 0, {me._f(z_r)})) '
                 f'| mat("debris", color={colors["debris"]})')

    # -- physics decoration ---------------------------------------------------
    # wall cloud (mesocyclone base): radius grows with the envelope top
    wall_r = r_top * 1.9
    L.append(f'wall_cloud = cyl({me._f(wall_r)}, {me._f(max(p.H * 0.06, 24.0))}, '
             f'segs={segs}, z0={me._f(p.H * 0.88)}) '
             f'| mat("wall_cloud", color={colors["cloud"]}, alpha=0.75)')

    # rain curtain at the wall-cloud edge (translucent shell)
    L.append(f'rain = cyl({me._f(wall_r * 1.12)}, {me._f(p.H * 0.82)}, segs={segs}, '
             f'z0={me._f(p.H * 0.06)}) '
             f'| mat("rain", color={colors["condensation"]}, alpha=0.22, '
             f'transmission=0.35, double_sided=false)')

    # lightning bolts: azimuths deterministic, count scales with debris_rings
    n_bolts = max(2, min(5, rings // 3))
    for b in range(n_bolts):
        az = 2.0 * math.pi * (b + 0.37) / n_bolts
        pts = _bolt_points(p.H * 0.985, 0.0, az, (0.0, 0.0),
                           jitter_amp=max(18.0, wall_r * 0.12))
        L.append(f'lightning_{b + 1} = tube({me._points_block(pts)}, '
                 f'r={me._f(max(p.R1 * 0.012, 0.6))}) '
                 f'| mat("lightning", color={colors["lightning"]}, '
                 f'emissive={colors["lightning"]}, alpha=0.95)')

    # surface-layer dust eddies: diameter ~ SI core radius, driven by u_max
    n_dust = max(4, min(10, rings))
    for d in range(n_dust):
        az = 2.0 * math.pi * (d + 0.5) / n_dust
        dist = rc_ground * (1.6 + 0.8 * math.sin(az * 2.3))
        radius = max(rc_ground * 0.55, 12.0) * (0.8 + 0.5 * math.cos(az * 3.1))
        cx, cy = math.cos(az) * dist, math.sin(az) * dist
        z0 = 2.5 + 1.5 * math.sin(az * 5.7)
        pts = _tilted_ring((cx, cy, z0), radius,
                           tilt_x=0.30 * math.sin(az * 4.4),
                           tilt_y=0.30 * math.cos(az * 2.9))
        L.append(f'dust_{d + 1} = tube({me._points_block(pts)}, '
                 f'r={me._f(max(rc_ground * 0.05, 0.9))}) '
                 f'| mat("dust", color={colors["dust"]}, roughness=0.95, alpha=0.8)')

    meta: Dict[str, Any] = {
        "scene": "storm_cinematic",
        "t_s": float(t),
        "segs": segs,
        "tube_points": tube_pts,
        "debris_rings": len(zz_rings),
        "lightning_bolts": n_bolts,
        "dust_vortices": n_dust,
        "wall_cloud_radius_m": round(wall_r, 2),
        "envelope_top_m": r_top,
        "si_rc_ground_m": rc_ground,
        "u_theta_max_ms": u_max,
        "si_funnel_max_m": float(np.max(si_condensation_funnel_height_aware(
            np.linspace(0.0, cfg.z_top_m, 256), cfg))),
        "si_funnel_threshold": "height-aware LCL ramp (cloud base); "
                               "замороженное ядро использует константный порог",
        "physics_decoration": {
            "lightning": "облачно-земные разряды у воронки; азимуты детерминированы, "
                         "повторяемость запуска 1:1 / deterministic cloud-to-ground "
                         "discharges near the funnel",
            "wall_cloud": "стенообразное основание мезоциклона; радиус = 1.9 R_env(H) "
                          "по букве T2 / mesocyclone base disc from the T2 envelope top",
            "dust_vortices": "приземные вихри-эдди; диаметр масштабирован r_c(0) SI-солвера, "
                             "подъём задаёт u_max / surface-layer eddy rings scaled by the "
                             "SI core radius",
            "rain": "полупрозрачная завеса осадков на краю стенового облака / translucent "
                    "rain curtain at the wall-cloud edge",
            "helix": "ось A2(z,t) винтового замыкания с подсветкой / emissive corkscrew "
                     "axis A2(z,t)",
        },
    }
    return "\n".join(L) + "\n", meta


def register() -> None:
    """Add storm_cinematic to the lab scene registry (idempotent).

    ~RU~
    Добавить storm_cinematic в реестр сцен лаборатории (идемпотентно).
    """
    if "storm_cinematic" not in me.SCENE_BUILDERS:
        me.SCENE_BUILDERS["storm_cinematic"] = \
            lambda p, cfg, prof, t: scene_script_storm_cinematic(p, cfg, prof, t)


register()


SCENE_FLAG_ALL = ("full", "corkscrew", "kelvin", "needles", "si_field",
                  "storm_cinematic")


def scene_script_needles_lab(p: "me.CorkscrewParams", cfg: "me.SiConfig",
                             prof: "me.ScalingProfile", t: float = 0.0
                             ) -> Tuple[str, Dict[str, Any]]:
    """Lab pi-antenna scene with the FIXED tier count (30 stations).

    The core builder maps the ``z_stations`` *solver* knob onto the antenna
    tier count, so a config that raises the solver resolution (fast_preview:
    20001) also multiplies the scene statements past the engine's 4096
    limit. The lab wrapper keeps the certified physics (30 tiers =
    N_STATIONS, four helical needles with the certified gamma, Kelvin LIA
    metadata) and stays inside the statement budget.

    ~RU~
    Лабораторная сцена пи-антенны с ФИКСИРОВАННЫМ числом ярусов (30).
    Билдер ядра отображает *решательскую* ручку ``z_stations`` на число
    ярусов антенны, поэтому конфиг с повышенным разрешением солвера
    (fast_preview: 20001) раздувает число операторов сцены за лимит
    движка в 4096. Лабораторная обёртка держит сертифицированную физику
    (30 ярусов = N_STATIONS, четыре винтовые иглы с сертифицированной
    гаммой, метаданные Кельвиновского спектра) и укладывается в лимит
    операторов.
    """
    segs = int(prof.get("scene_segs"))
    tube_pts = int(prof.get("tube_points"))
    stations = me.N_STATIONS
    lines: List[str] = ['units("m")']
    zz = np.linspace(0.02 * p.H, 0.99 * p.H, max(int(stations), 3))
    for i, z_r in enumerate(zz, start=1):
        r_env = float(me.envelope_straight(np.array([z_r]), p)[0])
        lines.append(f'tier_{i} = torus({me._f(r_env)}, '
                     f'{me._f(max(p.R1 * 0.02, 0.6))}, '
                     f'segs={min(segs, 96)}, at=(0, 0, {me._f(z_r)})) '
                     f'| mat("tier", color=(0.62, 0.58, 0.30))')
    for k in range(4):
        phi0 = me.TWO_PI * k / 4.0
        pts = []
        for x2, y2, z2 in me.corkscrew_tube_points(p, t, max(tube_pts, 64)):
            rr = math.hypot(x2, y2) + 2.0
            ang = math.atan2(y2, x2) + phi0
            pts.append((rr * math.cos(ang), rr * math.sin(ang), z2))
        pstr = me._points_block(pts)
        lines.append(f'needle_{k + 1} = tube({pstr}, '
                     f'r={me._f(max(p.R1 * 0.02, 0.5))}) '
                     f'| mat("needle", color=(0.80, 0.30, 0.12))')
    meta = {"scene": "needles", "stations": len(zz),
            "t_s": float(t),
            "gamma_pi_certified_s1": me.GAMMA_PI_CERTIFIED,
            "omega_1_LIA_rad_s": me.kelvin_lia_omega(1),
            "Q1_quality": me.kelvin_quality_factor(me.GAMMA_PI_CERTIFIED),
            "note": "ярусы фиксированы (30, N_STATIONS); ручка z_stations "
                    "влияет только на решатель / tiers fixed at 30 "
                    "(N_STATIONS); the z_stations knob only drives the solver"}
    return "\n".join(lines) + "\n", meta


#: shell-level scene overrides (the physics core stays byte-identical)
LAB_SCENE_OVERRIDES = {
    "needles": scene_script_needles_lab,
}


def generate_scene_lab(name: str, p: "me.CorkscrewParams", cfg: "me.SiConfig",
                       prof: "me.ScalingProfile", t: float, out_dir: Path,
                       formats: List[str], engine: ScultaEngine | None = None
                       ) -> Dict[str, Any]:
    """Tor - LAB scene generation: like master_equation.generate_scene but
    aware of every registered scene (including storm_cinematic) and of the
    storm theme colors. Writes the .sculta script always and the engine
    exports (glb/png/svg/stl/obj) when the binary is available.

    ~RU~
    Генерация сцены Tor - LAB: как master_equation.generate_scene, но знает
    все зарегистрированные сцены (включая storm_cinematic) и цвета темы
    Storm. .sculta-скрипт пишется всегда, экспорт движка
    (glb/png/svg/stl/obj) -- при наличии бинарника.
    """
    if name not in me.SCENE_BUILDERS:
        raise ValueError(f"unknown scene: {name}; "
                         f"choose from {sorted(me.SCENE_BUILDERS)}")
    engine = engine or ScultaEngine()
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    builder = LAB_SCENE_OVERRIDES.get(name) or me.SCENE_BUILDERS[name]
    code, meta = builder(p, cfg, prof, t)
    script_path = out_dir / f"scene_{name}.sculta"
    script_path.write_text(code, encoding="utf-8")
    meta["script"] = str(script_path)
    meta["exports"] = {}
    if not formats:
        return meta
    if not engine.available():
        meta["engine"] = ("scripts-only (движок не найден / engine not found; "
                          "сцены записаны как .sculta)")
        return meta
    stem = out_dir / f"scene_{name}"
    scene_flag = name in SCENE_FLAG_ALL
    try:
        engine.eval_pipe(
            code,
            out=stem.with_suffix(".glb") if "glb" in formats else None,
            render=stem.with_suffix(".png") if "png" in formats else None,
            draw=stem.with_suffix(".svg") if "svg" in formats else None,
            size=int(prof.get("render_size")), scene=scene_flag)
        meta["engine"] = engine.version()
        if "glb" in formats:
            meta["exports"]["glb"] = str(stem.with_suffix(".glb"))
        if "png" in formats:
            meta["exports"]["png"] = str(stem.with_suffix(".png"))
        if "svg" in formats:
            meta["exports"]["svg"] = str(stem.with_suffix(".svg"))
        for fmt in ("stl", "obj"):
            if fmt in formats:
                alt_path = stem.with_suffix(f".{fmt}")
                engine.eval_pipe(code, out=alt_path, scene=scene_flag)
                meta["exports"][fmt] = str(alt_path)
    except ScultaEngineError as exc:
        meta["engine_error"] = str(exc)
    return meta
