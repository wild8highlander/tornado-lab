# -*- coding: utf-8 -*-
"""Derived diagnostics for the 1 Hz physics timeline of Tor - LAB.

Every column here is a *closed-form* identity of master_equation.py evaluated
on the already-solved state -- no re-solving, no extra cost:

  * circulation        Gamma(R) = 2 pi R u_theta(R)          (Stokes)
  * swirl ratio        S = Gamma(R_env) / (2 pi R_env u_max) (dimensionless)
  * core vorticity     zeta(0) = 2 sqrt(e) u_max / r_c       (solid-core limit)
  * enstrophy proxy    zeta_c^2 * pi r_c^2                    (core-area integral)
  * kinetic energy     rho/2 INT u_theta^2 2 pi r dr          (Lamb-type profile)
  * pressure deficit   Delta p(0) = -1/2 e rho u_max^2        (axis minimum)
  * EF class           model u_max mapped onto the EF wind scale (proxy)
  * funnel aspect      H_trunk / R_funnel(50%H)

The EF mapping treats the model peak tangential wind as a 3-s gust proxy and
is annotated as such wherever it is shown. master_equation.py stays untouched.

~RU~
Производные диагностики для физической шкалы 1 Гц Tor - LAB. Каждая колонка
здесь -- *закрытая* тождественность master_equation.py, вычисленная на уже
решённом состоянии -- без пересчёта, без лишних затрат:

  * циркуляция         Гамма(R) = 2 pi R u_theta(R)          (Стокс)
  * отношение закрутки S = Гамма(R_env) / (2 pi R_env u_max)
  * завихренность ядра zeta(0) = 2 sqrt(e) u_max / r_c   (solid-core предел)
  * прокси-энстрофия   zeta_c^2 * pi r_c^2                 (интеграл по ядру)
  * кинетич. энергия   rho/2 INT u_theta^2 2 pi r dr       (профиль Лэмба)
  * дефицит давления   Delta p(0) = -1/2 e rho u_max^2       (минимум на оси)
  * класс EF           модельный u_max на шкале ветров EF (прокси)
  * аспект воронки     H_ствола / R_воронки(50%H)

Отображение EF считает модельный пиковый ветер прокси 3-секундного порыва и
везде помечается как таковое. master_equation.py остаётся нетронутым.
"""
from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

# EF (Enhanced Fujita) 3-second gust boundaries, m/s
EF_BOUNDS = ((29.0, "EF0"), (38.0, "EF1"), (49.0, "EF2"), (60.0, "EF3"),
             (74.0, "EF4"), (89.0, "EF5"))
EF_LABELS = ("EF0", "EF1", "EF2", "EF3", "EF4", "EF5")

# numpy>=2 renamed trapz -> trapezoid; numpy 1.26 (still allowed by
# requirements.txt) has only np.trapz. One compatibility alias keeps the
# whole shell importable on both lines (regression: 4 tests failed on 1.26).
_trapz = np.trapezoid if hasattr(np, "trapezoid") else np.trapz

# Height-aware condensation threshold (user-approved model decision):
# the surface LCL pressure drop ramps to ~0 at the cloud base, because the
# ambient air there is at its lifted-condensation level (RH -> 100%), so any
# pressure deficit condenses. The floor prevents the geometric blow-up of
# sqrt(-ln(ratio)) as the ratio tends to zero.
LCL_FLOOR_PA = 25.0


def condensation_threshold_height_aware(z: np.ndarray, cfg) -> np.ndarray:
    """LCL pressure-drop threshold Delta p_LCL(z) with the cloud-base ramp.

    ``Delta p_LCL(z) = max(delta_lcl_pa * (1 - z/z_top)^2, LCL_FLOOR_PA)``:
    the surface value ``delta_lcl_pa`` is calibrated against the surface
    dewpoint depression, and the quadratic ramp encodes that the ambient air
    approaches saturation at the cloud base (z_top). This is the shell-level
    parameterization approved as a lab decision; the frozen core keeps the
    constant threshold.

    ~RU~
    Порог перепада давления конденсации с высотным спадом: поверхностное
    значение ``delta_lcl_pa`` квадратично спадает к нулю у облачной базы
    (воздух там на своём уровне конденсации), с нижним пределом
    ``LCL_FLOOR_PA``, защищающим от расходимости sqrt(-ln(ratio)).
    """
    zz = np.maximum(np.asarray(z, dtype=float), 0.0)
    z_top = max(float(cfg.z_top_m), 1.0)
    ramp = np.clip(1.0 - zz / z_top, 0.0, 1.0)
    return np.maximum(float(cfg.delta_lcl_pa) * ramp * ramp, LCL_FLOOR_PA)


def si_condensation_funnel_height_aware(z: np.ndarray, cfg) -> np.ndarray:
    """Visible condensation funnel R_funnel(z) with the height-aware threshold.

    Same cyclostrophic deficit as the core solver,
    ``|Delta p(r,z)| = 1/2 e rho_s u_max(z)^2 exp(-(r/r_c(z))^2)``, but the
    LCL threshold decreases with height (see
    :func:`condensation_threshold_height_aware`), so the funnel is no longer
    cut off near the ground and reaches the cloud base: without the ramp the
    funnel died near ~300 m and never reached the 1200 m cloud.

    ~RU~
    Видимая конденсационная воронка R_funnel(z) с высотозависимым порогом:
    порог LCL спадает с высотой, поэтому воронка не обрывается у земли и
    достигает облачной базы (без спада она исчезала уже к ~300 м).
    """
    import master_equation as me

    z_arr = np.asarray(z, dtype=float)
    rc = me.si_r_c_profile(z_arr, cfg)
    um = me.si_u_max_profile(z_arr, cfg)
    p_axis = 0.5 * math.e * float(cfg.rho_s) * (um ** 2)
    thr = condensation_threshold_height_aware(z_arr, cfg)
    ratio = thr / np.maximum(p_axis, 1e-12)
    inside = ratio < 1.0
    r_funnel = np.zeros_like(z_arr, dtype=float)
    r_funnel[inside] = rc[inside] * np.sqrt(-np.log(np.clip(ratio[inside], 1e-12, 1.0)))
    return r_funnel


def ef_scale_class(u_max_ms: float) -> Tuple[int, str]:
    """Map a wind speed (m/s) onto the EF scale; below EF0 -> class -1.

    ~RU~
    Сопоставить скорость ветра (м/с) шкале EF; ниже EF0 -> класс -1.
    """
    cls = -1
    for i, (lo, _label) in enumerate(EF_BOUNDS):
        if u_max_ms >= lo:
            cls = i
    return cls, (EF_LABELS[cls] if cls >= 0 else "sub-EF0")


def extend_timeline_row(row: Dict[str, Any], p, cfg) -> Dict[str, Any]:
    """Add the derived diagnostic columns to one per-second timeline row.

    ``p`` is the CorkscrewParams of the run, ``cfg`` the SiConfig (for rho_s
    and z_top_m). Everything is computed from columns the row already has.

    ~RU~
    Добавить производные диагностические колонки в одну строку шкалы.
    ``p`` -- CorkscrewParams прогона, ``cfg`` -- SiConfig (для rho_s и
    z_top_m). Всё считается из колонок, которые в строке уже есть.
    """
    import master_equation as me

    rc = float(row.get("core_radius_diffusion_m", 0.0))
    u = float(row.get("u_theta_max_ms", 0.0))
    r_env = float(row.get("envelope_r_50_m", 0.0)) or 1.0
    r_fun = float(row.get("funnel_r_05_m", 0.0))  # near-ground condensation funnel
    rho = float(cfg.rho_s)

    gamma_core = me.design_circulation(rc, u, rc) if (u > 0 and rc > 0) else 0.0
    row["circulation_gamma_m2_s"] = round(gamma_core, 4)
    # core-to-envelope swirl compactness: Gamma(rc)/(2 pi R_env u_max) = rc/R_env
    row["swirl_ratio"] = round(gamma_core / max(2.0 * math.pi * r_env * u, 1e-12), 5)
    row["core_vorticity_1_s"] = round(me.design_core_vorticity(u, rc), 5) \
        if rc > 0 else 0.0

    zeta_c = row["core_vorticity_1_s"]
    row["enstrophy_proxy_m2_s2"] = round(zeta_c * zeta_c * math.pi * rc * rc, 3) \
        if rc > 0 else 0.0

    # kinetic-energy proxy: rho/2 * INT u_theta^2 2 pi r dr over 0..3 r_c
    if rc > 0 and u > 0:
        r_grid = np.linspace(0.0, 3.0 * rc, 49)
        u_grid = me.design_tangential_profile(r_grid, u, rc)
        integrand = u_grid * u_grid * r_grid
        ke = float(np.pi * rho * _trapz(integrand, r_grid))
        row["ke_proxy_j_per_m_height"] = round(ke, 2)
    else:
        row["ke_proxy_j_per_m_height"] = 0.0

    # Regression fix: the "minimum" deficit is the AXIS value (r = 0). The old
    # code evaluated it at r = rc, reporting -499.7 Pa instead of the true
    # axial minimum -1358 Pa (the committed tornado_state anchor).
    dp = me.design_pressure_deficit(np.array([0.0]), rho, u, rc) if rc > 0 \
        else np.array([0.0])
    row["delta_p_min_pa"] = round(float(dp[0]), 3)

    ef_num, ef_label = ef_scale_class(u)
    row["ef_class"] = ef_num
    row["ef_label"] = ef_label

    row["funnel_aspect_ratio"] = round(float(cfg.z_top_m) / max(r_fun, 1e-6), 3) \
        if r_fun > 0 else 0.0
    return row


EXTENDED_COLUMNS = [
    "circulation_gamma_m2_s", "swirl_ratio", "core_vorticity_1_s",
    "enstrophy_proxy_m2_s2", "ke_proxy_j_per_m_height", "delta_p_min_pa",
    "ef_class", "funnel_aspect_ratio",
]


# ---------------------------------------------------------------------------
# Data dictionary: every timeline column documented (ru + en + unit)
# ---------------------------------------------------------------------------

TIMELINE_COLUMN_DOCS: List[Dict[str, str]] = [
    {"column": "t_s", "ru": "модельное время", "en": "model time (1 Hz)",
     "unit": "s"},
    {"column": "precession_omega_rad_s", "ru": "скорость прецессии наклонной оси (W)",
     "en": "precession rate of the tilted axis (W)", "unit": "rad/s"},
    {"column": "precession_phase_rad", "ru": "фаза прецессии Omega_p*t (mod 2pi)",
     "en": "precession phase Omega_p*t (mod 2pi)", "unit": "rad"},
    {"column": "chirality_mid", "ru": "хиральность винта на H/2",
     "en": "corkscrew chirality at H/2", "unit": "-"},
    {"column": "axis_offset_mid_m", "ru": "смещение оси A2 от вертикали на H/2",
     "en": "lateral axis offset A2 at H/2", "unit": "m"},
    {"column": "helix_phase_mid_rad", "ru": "фаза спирали psi(H/2,t) (mod 2pi)",
     "en": "helix phase psi(H/2,t) (mod 2pi)", "unit": "rad"},
    {"column": "kelvin_eta_mid_m", "ru": "Кельвиновская волна eta(H/2,t)",
     "en": "Kelvin bending wave eta(H/2,t)", "unit": "m"},
    {"column": "kelvin_omega_rad_s", "ru": "частота изгибной волны",
     "en": "flexural wave frequency", "unit": "rad/s"},
    {"column": "envelope_r_05_m", "ru": "радиус огибающей T2 на 5%H",
     "en": "T2 envelope radius at 5%H", "unit": "m"},
    {"column": "envelope_r_25_m", "ru": "радиус огибающей T2 на 25%H",
     "en": "T2 envelope radius at 25%H", "unit": "m"},
    {"column": "envelope_r_50_m", "ru": "радиус огибающей T2 на 50%H",
     "en": "T2 envelope radius at 50%H", "unit": "m"},
    {"column": "envelope_r_75_m", "ru": "радиус огибающей T2 на 75%H",
     "en": "T2 envelope radius at 75%H", "unit": "m"},
    {"column": "envelope_r_95_m", "ru": "радиус огибающей T2 на 95%H",
     "en": "T2 envelope radius at 95%H", "unit": "m"},
    {"column": "funnel_r_05_m", "ru": "радиус конденсационной воронки SI на 5%H (порог LCL зависит от высоты)",
     "en": "SI condensation funnel radius at 5%H (height-aware LCL threshold)", "unit": "m"},
    {"column": "funnel_r_25_m", "ru": "радиус воронки SI на 25%H (высотозависимый порог)",
     "en": "SI funnel radius at 25%H (height-aware threshold)", "unit": "m"},
    {"column": "funnel_r_50_m", "ru": "радиус воронки SI на 50%H (высотозависимый порог)",
     "en": "SI funnel radius at 50%H (height-aware threshold)", "unit": "m"},
    {"column": "funnel_r_75_m", "ru": "радиус воронки SI на 75%H (высотозависимый порог)",
     "en": "SI funnel radius at 75%H (height-aware threshold)", "unit": "m"},
    {"column": "funnel_r_95_m", "ru": "радиус воронки SI на 95%H (высотозависимый порог)",
     "en": "SI funnel radius at 95%H (height-aware threshold)", "unit": "m"},
    {"column": "si_rc_ground_m", "ru": "ядро r_c(0) SI-солвера у земли",
     "en": "SI core radius r_c(0) at the ground", "unit": "m"},
    {"column": "si_rc_top_m", "ru": "ядро r_c(z_top) SI-солвера",
     "en": "SI core radius r_c(z_top)", "unit": "m"},
    {"column": "core_radius_diffusion_m",
     "ru": "ядро точной диффузии R_c^2=R_c0^2+4 nu t",
     "en": "exact NS core diffusion R_c^2=R_c0^2+4 nu t", "unit": "m"},
    {"column": "pumping_w_mid_ms", "ru": "осевая накачка винта w(H/2,t)",
     "en": "axial corkscrew pumping w(H/2,t)", "unit": "m/s"},
    {"column": "u_theta_max_ms", "ru": "пиковая тангенциальная скорость (SI)",
     "en": "peak tangential wind (SI)", "unit": "m/s"},
    {"column": "zeta_axis_ground_1_s", "ru": "вертикальная завихренность на оси у земли",
     "en": "axis vorticity at the ground", "unit": "1/s"},
    {"column": "circulation_gamma_m2_s",
     "ru": "циркуляция Гамма(R_env) = 2 pi R u_theta(R) (Стокс)",
     "en": "circulation Gamma(R_env) = 2 pi R u_theta(R) (Stokes)",
     "unit": "m^2/s"},
    {"column": "swirl_ratio",
     "ru": "отношение закрутки S = Gamma/(2 pi R_env u_max)",
     "en": "swirl ratio S = Gamma/(2 pi R_env u_max)", "unit": "-"},
    {"column": "core_vorticity_1_s",
     "ru": "завихренность ядра zeta(0)=2 sqrt(e) u_max/r_c",
     "en": "core vorticity zeta(0)=2 sqrt(e) u_max/r_c", "unit": "1/s"},
    {"column": "enstrophy_proxy_m2_s2",
     "ru": "прокси-энстрофия zeta_c^2 pi r_c^2",
     "en": "enstrophy proxy zeta_c^2 pi r_c^2", "unit": "m^2/s^2"},
    {"column": "ke_proxy_j_per_m_height",
     "ru": "прокси кинетической энергии rho/2 INT u^2 2 pi r dr (0..3 r_c)",
     "en": "KE proxy rho/2 INT u^2 2 pi r dr (0..3 r_c)", "unit": "J/m"},
    {"column": "delta_p_min_pa",
     "ru": "циклострофический дефицит давления на оси Delta p(0)",
     "en": "cyclostrophic pressure deficit on the axis Delta p(0)", "unit": "Pa"},
    {"column": "ef_class",
     "ru": "класс EF по пиковому ветру (прокси 3-с порыва)",
     "en": "EF class from peak wind (3-s gust proxy)", "unit": "-"},
    {"column": "funnel_aspect_ratio",
     "ru": "отношение высоты ствола к радиусу воронки на 50%H",
     "en": "trunk height over funnel radius at 50%H", "unit": "-"},
]


def write_data_dictionary_csv(path: Path) -> Path:
    """Save the column dictionary next to the raw data (data_dictionary.csv).

    ~RU~
    Сохранить словарь колонок рядом с сырыми данными (data_dictionary.csv).
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["column", "ru", "en", "unit"])
        w.writeheader()
        for row in TIMELINE_COLUMN_DOCS:
            w.writerow(row)
    return path
