"""Зеркальные гиперболы на плоскости (x, y) и их вход во второй (пронзающий) цилиндр.

Аналитическая база:
Классическая бездивергентная гиперболическая функция тока:
    Ψ_hyp(x, y, z) = Λ(z) * (x_rot * y_rot)
где (x_rot, y_rot) повёрнуты на угол φ_hyp.
Поле скорости в плоскости (x, y):
    u_x = +∂Ψ/∂y,   u_y = -∂Ψ/∂x
Тождество: ∂u_x/∂x + ∂u_y/∂y = 0 (машинная точность).

Физическая интерпретация пользователя:
- Первая пара зеркальных гипербол (xy > 0): потоки, спускающиеся с неба.
- Зеркальная пара гипербол (xy < 0): потоки, идущие снизу от земли.
- На входе в пронзающий цилиндр (r <= R_pierce) измеряется поток конвергенции
  (усиливает импульс и расширяет ядро) против бокового сдвига/сноса
  (размывает частицы и разрушает иглы).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class HyperbolaConfig:
    """Параметры наложенного гиперболического поля ветров."""

    strain_rate_s1: float = 0.015       # амплитуда гиперболического сдвига Λ_0 (с⁻¹)
    angle_deg: float = 0.0              # поворот осей зеркальных гипербол
    sky_down_bias: float = 0.45         # амплитуда вертикальной нисходящей фазы (м/с на 100 м)
    ground_up_bias: float = 0.40        # амплитуда вертикальной восходящей фазы (м/с на 100 м)
    crosswind_drift_x_ms: float = 0.0   # асимметричный боковой снос по X (м/с)
    crosswind_drift_y_ms: float = 0.0   # асимметричный боковой снос по Y (м/с)
    z_top_m: float = 1200.0
    R_pierce_m: float = 42.0


def mirror_hyperbola_field_3d(
    X: np.ndarray,
    Y: np.ndarray,
    Z: np.ndarray,
    hcfg: HyperbolaConfig,
) -> dict:
    """Вычисляет 3D-поле зеркальных гипербол на сетке (X, Y, Z)."""
    phi = math.radians(hcfg.angle_deg)
    c, s = math.cos(phi), math.sin(phi)
    xr = c * X + s * Y
    yr = -s * X + c * Y

    z_norm = np.clip(Z / max(hcfg.z_top_m, 1.0), 0.0, 1.0)
    # Профиль по высоте: сильнее в нижней и верхней зонах обмена
    lam = hcfg.strain_rate_s1 * (0.65 + 0.35 * np.cos(math.pi * z_norm))

    # Функция тока зеркальных гипербол: Ψ = Λ(z) * xr * yr
    psi_hyp = lam * xr * yr

    # Скорость в повёрнутых координатах (∂xr u_xr + ∂yr u_yr = 0 тождественно!)
    ux_r = lam * xr
    uy_r = -lam * yr

    # Обратный поворот в (x, y) + возможный асимметричный боковой снос
    ux = c * ux_r - s * uy_r + hcfg.crosswind_drift_x_ms * (0.4 + 0.6 * z_norm)
    uy = s * ux_r + c * uy_r + hcfg.crosswind_drift_y_ms * (0.4 + 0.6 * z_norm)

    # Вертикальные фазовые коридоры зеркальных гипербол:
    # квадранты xr*yr > 0 -> спуск с неба (uz < 0)
    # квадранты xr*yr < 0 -> подъём снизу (uz > 0)
    r2 = xr**2 + yr**2
    quad_sign = np.tanh((xr * yr) / max((hcfg.R_pierce_m * 1.5) ** 2, 1.0))
    envelope_r = np.exp(-r2 / max((4.0 * hcfg.R_pierce_m) ** 2, 1.0))
    uz_sky = -hcfg.sky_down_bias * 25.0 * np.maximum(quad_sign, 0.0) * (0.3 + 0.7 * z_norm) * envelope_r
    uz_ground = hcfg.ground_up_bias * 25.0 * np.maximum(-quad_sign, 0.0) * (1.0 - 0.6 * z_norm) * envelope_r
    uz = uz_sky + uz_ground

    # Вход гиперболических потоков во второй (пронзающий) цилиндр r <= R_pierce
    R = np.sqrt(X**2 + Y**2)
    r_safe = np.maximum(R, 1e-6)
    u_radial = (ux * X + uy * Y) / r_safe

    # Усредняем радиальный поток на кромке пронзающего цилиндра
    shell_mask = np.abs(R - hcfg.R_pierce_m) <= max(0.35 * hcfg.R_pierce_m, 12.0)
    if np.any(shell_mask):
        mean_inflow_into_pierce = float(-np.mean(u_radial[shell_mask]))
        max_shear_at_pierce = float(np.max(np.sqrt(ux[shell_mask] ** 2 + uy[shell_mask] ** 2)))
    else:
        mean_inflow_into_pierce = 0.0
        max_shear_at_pierce = 0.0

    # Оценка бокового сноса (асимметрии)
    drift_mag = float(math.hypot(hcfg.crosswind_drift_x_ms, hcfg.crosswind_drift_y_ms))

    # Проверка аналитической двумерной бездивергентности гипербол (без внешнего сноса)
    ux_pure = c * ux_r - s * uy_r
    uy_pure = s * ux_r + c * uy_r

    return {
        "psi_hyp": psi_hyp,
        "u_x": ux,
        "u_y": uy,
        "u_z": uz,
        "ux_pure": ux_pure,
        "uy_pure": uy_pure,
        "quad_sign": quad_sign,
        "mean_inflow_into_pierce_ms": mean_inflow_into_pierce,
        "max_shear_at_pierce_ms": max_shear_at_pierce,
        "crosswind_drift_mag_ms": drift_mag,
    }


def needle_survival_index(
    u_drift_ms: np.ndarray | float,
    anchoring_speed_ms: float = 12.0,
    shear_ratio: np.ndarray | float = 0.0,
) -> np.ndarray | float:
    """Индекс сохранности игл S_needle ∈ (0, 1] против бокового сноса и размывания частиц.

    Когда боковой снос и сдвиг малы — S_needle -> 1 (иглы удерживают ствол).
    Когда снос превосходит удерживающий масштаб — S_needle падает (размывание частиц).
    """
    u_d = np.asarray(u_drift_ms, dtype=float)
    s_r = np.asarray(shear_ratio, dtype=float)
    denom = 1.0 + (u_d / max(anchoring_speed_ms, 1e-6)) ** 2 + 0.35 * np.maximum(s_r, 0.0) ** 2
    out = 1.0 / denom
    return float(out) if np.ndim(out) == 0 else out
