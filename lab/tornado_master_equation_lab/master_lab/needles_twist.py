"""Физико-аналитическая модель игл («заклёпки и винтики») и очагов завихрений.

Включает:
1. Параболические траектории подъёма частиц вверх вокруг конического ствола:
       r(t) = (R_branch - a) + a * t²,   z(t) = z0 + h * t
2. Исправленный инкремент поворота Родрига:
       ΔB_θ[u] = B_θ[u] - u = sin(θ_eff)(n × u_⊥) - (1 - cos(θ_eff)) u_⊥
   (убрано паразитное слагаемое +u, которое давало накачку вместо поворота).
3. Вторичные точечные очаги новых завихрений (пыль, земля, капли воды, воздух)
   с проверяемыми угловыми масштабами θ_macro = π/30 и θ_micro = π/1200.
4. Бездивергентная связь с атмосферой через векторный потенциал δu = ∇ × A.
"""

from __future__ import annotations

import math
from typing import Dict, List, Tuple
import numpy as np
from .config import ControlVector, PHI


def rodrigues_twist_increment(
    u: np.ndarray,
    omega: np.ndarray,
    theta_rad: float,
    gain: float = 1.0,
    delta: float = 1e-3,
    gate_q: float = 0.5,
) -> np.ndarray:
    """Исправленный инкремент поворота Родрига B_θ[u] - u.

    u, omega: массивы формы (..., 3).
    """
    omega_norm = np.linalg.norm(omega, axis=-1, keepdims=True)
    omega_rms = float(np.sqrt(np.mean(omega_norm**2))) + 1e-12
    n = omega / np.sqrt(omega_norm**2 + delta**2)

    gate = np.clip((omega_norm - gate_q * omega_rms) / omega_rms, 0.0, 1.0)
    theta_eff = theta_rad * gain * gate * (omega_norm / np.sqrt(omega_norm**2 + delta**2))

    u_par = np.sum(u * n, axis=-1, keepdims=True) * n
    u_perp = u - u_par
    cross_nu = np.cross(n, u_perp)
    return np.sin(theta_eff) * cross_nu - (1.0 - np.cos(theta_eff)) * u_perp


def parabolic_needle_tracks(
    cfg: ControlVector,
    n_points: int = 80,
) -> List[Dict[str, np.ndarray]]:
    """Строит параболические восходящие ветви игл (заклёпки/винтики) вокруг ствола."""
    tracks = []
    circulations = cfg.seed_circulations
    n_br = cfg.n_parabolic_branches

    for j in range(n_br):
        # Чередование радиусов с золотым отношением φ (как в φ-seed из PHI-GYRE)
        r_branch = cfg.r0_m * (PHI if j % 2 == 1 else 1.0)
        phi0 = 2.0 * math.pi * j / n_br
        t = np.linspace(0.0, 1.0, n_points)

        r = (r_branch - cfg.parabola_a * 0.35) + cfg.parabola_a * (t**2)
        z = cfg.z_top_m * t
        # Угловое закручивание ветви по мере подъёма: макро + микро шаг (π/30, π/1200)
        n_turns = 2.5
        twist = (
            2.0 * math.pi * n_turns * t
            + (cfg.needle_twist_macro_rad * 20.0 + cfg.needle_twist_micro_rad * 200.0) * (t**1.5)
        )
        az = phi0 + twist
        x = r * np.cos(az)
        y = r * np.sin(az)

        gamma_j = circulations[j % len(circulations)]
        tracks.append(
            {
                "branch_id": j,
                "gamma": gamma_j,
                "x": x,
                "y": y,
                "z": z,
                "r": r,
                "azimuth": az,
            }
        )
    return tracks


def nucleation_sites_list(cfg: ControlVector, seed: int = 42) -> Dict[str, np.ndarray]:
    """Генерирует координаты очагов вторичных завихрений (пыль, земля, капли, воздух)."""
    rng = np.random.default_rng(seed)
    n = cfg.n_nucleation_sites
    # Распределение по высоте: плотнее у земли (втягивание частиц), часть вдоль ствола
    z = cfg.z_top_m * (rng.beta(1.2, 2.2, size=n))
    # Радиус вокруг конуса ствола
    r_cone = cfg.r0_m + cfg.alpha_c * z
    r = r_cone * rng.uniform(0.6, 1.8, size=n)
    az = rng.uniform(0.0, 2.0 * math.pi, size=n)

    # Типы угловой закрутки: чередуем макро (π/30) и микро (π/1200)
    is_macro = np.arange(n) % 2 == 0
    angles = np.where(is_macro, cfg.needle_twist_macro_rad, cfg.needle_twist_micro_rad)
    # Вектор-ориентация очага (наклонённая к конусу ось)
    tilt = angles
    tx = -np.sin(az) * np.cos(tilt)
    ty = np.cos(az) * np.cos(tilt)
    tz = np.sin(tilt)
    weights = np.where(is_macro, cfg.w_filament + cfg.w_subvortex, cfg.w_kelvin)

    return {
        "x": r * np.cos(az),
        "y": r * np.sin(az),
        "z": z,
        "r": r,
        "azimuth": az,
        "angle_rad": angles,
        "is_macro": is_macro,
        "tx": tx,
        "ty": ty,
        "tz": tz,
        "weight": weights,
    }


def divergence_free_needle_perturbation_3d(
    nx: int = 24,
    ny: int = 24,
    nz: int = 24,
    cfg: ControlVector | None = None,
    *, axes: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None,
    sigma_m: float | None = None,
) -> Dict[str, float | np.ndarray]:
    """Строит 3D бездивергентное возмущение δu = ∇ × A от очагов игл.

    Проверяет отношение ||∇·δu|| / ||∇δu|| (должно быть около машинного/сеточного нуля).
    """
    if cfg is None:
        cfg = ControlVector()

    lim = cfg.domain_radius_m * 0.6
    xs = np.linspace(-lim, lim, nx)
    ys = np.linspace(-lim, lim, ny)
    zs = np.linspace(0.0, cfg.z_top_m, nz)
    if axes is not None:
        xs, ys, zs = axes
        if tuple(map(len, axes)) != (nx, ny, nz):
            raise ValueError('axes must match grid dimensions')
    dx, dy, dz = xs[1] - xs[0], ys[1] - ys[0], zs[1] - zs[0]
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")

    sites = nucleation_sites_list(cfg)
    sigma = max(cfg.needle_core_m * 6.0, 2.0 * dx) if sigma_m is None else sigma_m
    if not 0 < sigma < np.inf:
        raise ValueError("Invalid needle width")

    Ax = np.zeros_like(X)
    Ay = np.zeros_like(Y)
    Az = np.zeros_like(Z)

    for i in range(cfg.n_nucleation_sites):
        d2 = (X - sites["x"][i]) ** 2 + (Y - sites["y"][i]) ** 2 + (Z - sites["z"][i]) ** 2
        gauss = np.exp(-0.5 * d2 / (sigma**2))
        amp = cfg.nucleation_strength * cfg.u_max_ref * sites["weight"][i] * sigma
        Ax += amp * sites["tx"][i] * gauss
        Ay += amp * sites["ty"][i] * gauss
        Az += amp * sites["tz"][i] * gauss

    # δu = ∇ × A (центральные разности на 3D-сетке)
    dAz_dy = np.gradient(Az, dy, axis=1)
    dAy_dz = np.gradient(Ay, dz, axis=2)
    dAx_dz = np.gradient(Ax, dz, axis=2)
    dAz_dx = np.gradient(Az, dx, axis=0)
    dAy_dx = np.gradient(Ay, dx, axis=0)
    dAx_dy = np.gradient(Ax, dy, axis=1)

    du_x = dAz_dy - dAy_dz
    du_y = dAx_dz - dAz_dx
    du_z = dAy_dx - dAx_dy

    # Проверка дивергенции ∇ · δu во внутренних узлах
    div = (
        np.gradient(du_x, dx, axis=0)
        + np.gradient(du_y, dy, axis=1)
        + np.gradient(du_z, dz, axis=2)
    )
    # Исключаем 2 крайних слоя сетки (граничный артефакт np.gradient)
    s = (slice(2, -2), slice(2, -2), slice(2, -2))
    grad_mag = np.sqrt(
        np.gradient(du_x, dx, axis=0)[s] ** 2
        + np.gradient(du_y, dy, axis=1)[s] ** 2
        + np.gradient(du_z, dz, axis=2)[s] ** 2
    )
    div_ratio = float(np.sqrt(np.mean(div[s] ** 2)) / (np.sqrt(np.mean(grad_mag**2)) + 1e-12))

    # Нормальная метрика отклика завихренности
    wx = np.gradient(du_z, dy, axis=1) - np.gradient(du_y, dz, axis=2)
    wy = np.gradient(du_x, dz, axis=2) - np.gradient(du_z, dx, axis=0)
    wz = np.gradient(du_y, dx, axis=0) - np.gradient(du_x, dy, axis=1)
    omega_rms = float(np.sqrt(np.mean(wx**2 + wy**2 + wz**2)))

    return {
        "div_to_grad_ratio": div_ratio,
        "omega_rms": omega_rms,
        "max_speed_ms": float(np.max(np.sqrt(du_x**2 + du_y**2 + du_z**2))),
        "du_x": du_x,
        "du_y": du_y,
        "du_z": du_z,
    }


def needle_twist_effect_metric(
    theta_rad: float,
    cfg: ControlVector,
    n_samples: int = 200,
) -> Dict[str, float]:
    """Оценивает локальный эффект углового поворота θ_rad на скорость и завихренность."""
    rng = np.random.default_rng(7)
    u = rng.normal(0.0, cfg.u_max_ref * 0.4, size=(n_samples, 3))
    omega = rng.normal(0.0, 0.5, size=(n_samples, 3))

    du = rodrigues_twist_increment(
        u, omega, theta_rad=theta_rad, gain=cfg.gain, delta=cfg.delta_reg, gate_q=cfg.gate_q
    )
    u_new = u + du
    norm_u = np.linalg.norm(u, axis=-1)
    norm_new = np.linalg.norm(u_new, axis=-1)
    # Доля поперечного поворота и относительная ошибка нормы (для точного Родрига = ~0)
    rel_norm_drift = float(np.max(np.abs(norm_new - norm_u) / (norm_u + 1e-12)))
    rel_kick_mag = float(np.mean(np.linalg.norm(du, axis=-1) / (norm_u + 1e-12)))

    return {
        "theta_rad": float(theta_rad),
        "theta_deg": math.degrees(theta_rad),
        "rel_kick_magnitude": rel_kick_mag,
        "max_rel_norm_drift": rel_norm_drift,
    }
