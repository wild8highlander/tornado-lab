"""Оператор бокового цилиндра S_cyl, переводящий ствол в коническую конструкцию.

Реализует геометрическую огибающую W_cyl(r, z), радиальный приток, сдвиг закрутки
и перекрёстное взаимодействие с основным стволом (в том числе вычисление числа
закрутки / Swirl ratio S).
"""

from __future__ import annotations

import math
import numpy as np
from .config import ControlVector


def lateral_cylinder_envelope(R: np.ndarray, Z: np.ndarray, cfg: ControlVector) -> np.ndarray:
    """Гладкая пространственная маска бокового цилиндра W_cyl(r, z) ∈ [0, 1]."""
    if not cfg.cyl_enabled:
        return np.zeros_like(R)

    radial = np.exp(-0.5 * ((R - cfg.R_cyl_m) / max(cfg.cyl_thickness_m, 1e-6)) ** 2)
    # Гладкие границы по высоте [cyl_z_min_m, cyl_z_max_m]
    h_scale = max(0.08 * (cfg.cyl_z_max_m - cfg.cyl_z_min_m), 10.0)
    z_low = 0.5 * (1.0 + np.tanh((Z - cfg.cyl_z_min_m) / h_scale))
    z_high = 0.5 * (1.0 - np.tanh((Z - cfg.cyl_z_max_m) / h_scale))
    return radial * z_low * z_high


def lateral_cylinder_velocity(R: np.ndarray, Z: np.ndarray, cfg: ControlVector) -> dict:
    """Индуцированное поле скорости бокового цилиндра u_cyl(r, z)."""
    W = lateral_cylinder_envelope(R, Z, cfg)
    # Профиль притока: усиливается у земли (пограничный слой), ослабевает к верхней кромке
    z_norm = np.clip((Z - cfg.cyl_z_min_m) / max(cfg.cyl_z_max_m - cfg.cyl_z_min_m, 1.0), 0.0, 1.0)
    inflow_height_weight = 1.0 - 0.65 * z_norm

    u_r_cyl = -cfg.u_inflow_ms * inflow_height_weight * W
    u_theta_cyl = cfg.cyl_swirl_boost * cfg.u_inflow_ms * np.sqrt(z_norm + 0.1) * W
    # Массовый баланс в приточном слое направляет поток вверх внутри стенки
    u_z_cyl = 0.45 * cfg.u_inflow_ms * z_norm * W

    return {
        "envelope": W,
        "u_r_cyl": u_r_cyl,
        "u_theta_cyl": u_theta_cyl,
        "u_z_cyl": u_z_cyl,
    }


def lateral_cylinder_operator(
    R: np.ndarray,
    Z: np.ndarray,
    u_r: np.ndarray,
    u_theta: np.ndarray,
    u_z: np.ndarray,
    cfg: ControlVector,
) -> dict:
    """Оператор бокового цилиндра S_cyl с честным перекрёстным членом.

    В импульсной записи возвращает вклады ускорений (S_r, S_theta, S_z),
    включая нелинейный перекрёстный член (u · ∇)u_cyl + (u_cyl · ∇)u,
    а также оценку числа закрутки (Swirl ratio) S(z).
    """
    cyl = lateral_cylinder_velocity(R, Z, cfg)
    if not cfg.cyl_enabled:
        zeros = np.zeros_like(R)
        return {
            **cyl,
            "S_r": zeros,
            "S_theta": zeros,
            "S_z": zeros,
            "swirl_ratio": np.zeros(R.shape[0]),
            "cone_angle_eff_deg": 0.0,
        }

    r_1d = R[0, :]
    z_1d = Z[:, 0]
    r_safe = np.maximum(R, 1e-6)

    ur_c, ut_c, uz_c = cyl["u_r_cyl"], cyl["u_theta_cyl"], cyl["u_z_cyl"]

    # Производные для честного перекрёстного члена адвекции (в цилиндрических координатах)
    dur_dr = np.gradient(u_r, r_1d, axis=1)
    dur_dz = np.gradient(u_r, z_1d, axis=0)
    dut_dr = np.gradient(u_theta, r_1d, axis=1)
    dut_dz = np.gradient(u_theta, z_1d, axis=0)
    duz_dr = np.gradient(u_z, r_1d, axis=1)
    duz_dz = np.gradient(u_z, z_1d, axis=0)

    durc_dr = np.gradient(ur_c, r_1d, axis=1)
    durc_dz = np.gradient(ur_c, z_1d, axis=0)
    dutc_dr = np.gradient(ut_c, r_1d, axis=1)
    dutc_dz = np.gradient(ut_c, z_1d, axis=0)
    duzc_dr = np.gradient(uz_c, r_1d, axis=1)
    duzc_dz = np.gradient(uz_c, z_1d, axis=0)

    # -(u · ∇)u_cyl - (u_cyl · ∇)u + центробежное/Кориолисово сцепление (2 u_θ u_θc / r)
    S_r = -(u_r * durc_dr + u_z * durc_dz + ur_c * dur_dr + uz_c * dur_dz) + (2.0 * u_theta * ut_c) / r_safe
    S_theta = -(u_r * dutc_dr + u_z * dutc_dz + ur_c * dut_dr + uz_c * dut_dz) - (
        u_r * ut_c + ur_c * u_theta
    ) / r_safe
    S_z = -(u_r * duzc_dr + u_z * duzc_dz + ur_c * duz_dr + uz_c * duz_dz)

    # Оценка числа закрутки Swirl ratio S(z) = (R_cyl * Γ) / (2 * H_in * Q_in)
    # Здесь упрощённая локальная оценка: |u_θ(R_cyl)| / max(|u_r(R_cyl)|, ε) * (R_cyl / z_top)
    idx_cyl = int(np.argmin(np.abs(r_1d - cfg.R_cyl_m)))
    aspect = cfg.R_cyl_m / max(cfg.z_top_m, 1.0)
    swirl_ratio = (
        np.abs(u_theta[:, idx_cyl] + ut_c[:, idx_cyl])
        / np.maximum(np.abs(u_r[:, idx_cyl] + ur_c[:, idx_cyl]), 1e-3)
        * aspect
    )

    alpha_eff = cfg.alpha_c + cfg.cyl_cone_coupling * max(cfg.u_inflow_ms, 0.0)
    cone_angle_eff_deg = math.degrees(math.atan(alpha_eff))

    return {
        **cyl,
        "S_r": S_r,
        "S_theta": S_theta,
        "S_z": S_z,
        "swirl_ratio": swirl_ratio,
        "cone_angle_eff_deg": cone_angle_eff_deg,
    }
