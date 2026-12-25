"""Конический профиль ядра r_c(z) и исправленные циклострофические тождества.

Обратите внимание на важное исправление относительно исходного PDF:
для профиля u_θ(r) = u_max (r/r_c) exp(-(r² - r_c²)/(2 r_c²)) = √e u_max (r/r_c) exp(-r²/(2 r_c²))
точная осевая завихренность при r -> 0 равна:
    ζ(0) = 2 * √e * u_max / r_c ≈ 3.2974 * u_max / r_c
а не 2 * u_max / r_c.
"""

from __future__ import annotations

import math
import numpy as np
from .config import ControlVector


def r_c_profile(z: np.ndarray, cfg: ControlVector) -> np.ndarray:
    """Вычисляет радиус ядра r_c(z) в метрах."""
    z_arr = np.asarray(z, dtype=float)
    alpha_eff = cfg.alpha_c
    if cfg.cyl_enabled:
        alpha_eff = cfg.alpha_c + cfg.cyl_cone_coupling * max(cfg.u_inflow_ms, 0.0)

    if cfg.cone_mode == "cylinder":
        return np.full_like(z_arr, cfg.r0_m)
    if cfg.cone_mode == "linear":
        return cfg.r0_m + alpha_eff * np.maximum(z_arr, 0.0)
    if cfg.cone_mode == "smooth_tanh":
        z_pos = np.maximum(z_arr, 0.0)
        return cfg.r0_m + alpha_eff * z_pos * (0.35 + 0.65 * np.tanh(z_pos / cfg.z_trans_m))
    raise ValueError(f"Неизвестный cone_mode: {cfg.cone_mode}")


def dr_c_dz(z: np.ndarray, cfg: ControlVector) -> np.ndarray:
    """Численная производная dr_c/dz (центральная разность)."""
    z_arr = np.asarray(z, dtype=float)
    eps = 1e-3
    return (r_c_profile(z_arr + eps, cfg) - r_c_profile(np.maximum(z_arr - eps, 0.0), cfg)) / (
        eps + np.minimum(z_arr, eps)
    )


def u_max_profile(z: np.ndarray, cfg: ControlVector) -> np.ndarray:
    """Высотная зависимость пиковой тангенциальной скорости u_max(z)."""
    rc = r_c_profile(z, cfg)
    if cfg.conserve_circulation:
        return cfg.gamma_0 / (2.0 * math.pi * rc)
    return np.full_like(rc, cfg.u_max_ref)


def zeta_axis_exact(z: np.ndarray, cfg: ControlVector) -> np.ndarray:
    """Точная осевая завихренность ζ(0, z) = 2 * √e * u_max(z) / r_c(z)."""
    rc = r_c_profile(z, cfg)
    um = u_max_profile(z, cfg)
    return 2.0 * math.sqrt(math.e) * um / rc


def zeta_axis_legacy_pdf(z: np.ndarray, cfg: ControlVector) -> np.ndarray:
    """Формула из исходного PDF (без √e) — оставлена только для сравнения в тестах."""
    rc = r_c_profile(z, cfg)
    um = u_max_profile(z, cfg)
    return 2.0 * um / rc


def conical_tornado_state(R: np.ndarray, Z: np.ndarray, cfg: ControlVector) -> dict:
    """Возвращает поля конического ствола на 2D-сетке (R, Z)."""
    rc = r_c_profile(Z, cfg)
    um = u_max_profile(Z, cfg)
    eta = R / rc

    # Тангенциальная скорость (обобщение формулы (5) на r_c(z))
    u_theta = um * eta * np.exp(-0.5 * (eta**2 - 1.0))

    # Точное циклострофическое давление на каждом уровне z (формула (13) с r_c(z))
    delta_p = -0.5 * math.e * cfg.rho_s * (um**2) * np.exp(-(eta**2))

    # Аналитический радиальный градиент давления ∂Δp/∂r = ρ u_θ² / r
    dp_dr_analytic = np.where(
        R > 1e-12,
        cfg.rho_s * (u_theta**2) / np.maximum(R, 1e-12),
        0.0,
    )

    # Вертикальный градиент давления ∂Δp/∂z (движущая сила конического восходящего потока)
    if Z.ndim == 2 and Z.shape[0] > 1:
        dp_dz = np.gradient(delta_p, Z[:, 0], axis=0)
    elif Z.ndim == 3 and Z.shape[2] > 1:
        dp_dz = np.gradient(delta_p, Z[0, 0, :], axis=2)
    else:
        dp_dz = np.zeros_like(delta_p)

    # Циркуляция Стокса Γ(r, z) = 2π r u_θ(r, z)
    gamma = 2.0 * math.pi * R * u_theta

    # Меридиональная скорость через автомодельную функцию тока Стокса
    # ψ(r, z) = 0.5 * w_scale * r_c(z)² * (1 - exp(-η²))
    # => u_r = -(1/r) ∂ψ/∂z, u_z = (1/r) ∂ψ/∂r  (гарантирует div u = 0)
    w_scale = cfg.w_up_peak_ms
    rc_slope = dr_c_dz(Z, cfg)
    u_z_cone = w_scale * np.exp(-(eta**2))
    dpsi_dz = w_scale * rc * rc_slope * (1.0 - (1.0 + eta**2) * np.exp(-(eta**2)))
    u_r_cone = np.where(R > 1e-9, -dpsi_dz / np.maximum(R, 1e-9), 0.0)

    return {
        "r_c": rc,
        "u_max": um,
        "eta": eta,
        "u_theta": u_theta,
        "u_r": u_r_cone,
        "u_z": u_z_cone,
        "delta_p": delta_p,
        "dp_dr_analytic": dp_dr_analytic,
        "dp_dz": dp_dz,
        "gamma": gamma,
        "zeta_axis": zeta_axis_exact(Z, cfg),
    }


def condensation_funnel_radius(z_1d: np.ndarray, cfg: ControlVector) -> np.ndarray:
    """Конденсационный радиус видимой воронки R_funnel(z) из |Δp(r,z)| >= Δp_LCL.

    Если на оси |Δp(0, z)| < Δp_LCL, воронка на данной высоте ещё не сконденсировалась (0.0).
    """
    rc = r_c_profile(z_1d, cfg)
    um = u_max_profile(z_1d, cfg)
    p_axis = 0.5 * math.e * cfg.rho_s * (um**2)
    ratio = cfg.delta_lcl_pa / np.maximum(p_axis, 1e-12)
    inside = ratio < 1.0
    r_funnel = np.zeros_like(z_1d, dtype=float)
    r_funnel[inside] = rc[inside] * np.sqrt(-np.log(np.clip(ratio[inside], 1e-12, 1.0)))
    return r_funnel
