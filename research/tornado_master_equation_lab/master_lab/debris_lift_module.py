"""Модуль подъёма частиц, вязкости, силы и давления иглами-«заклёпками и винтами».

Физическая концепция пользователя:
Параболические иглы («заклёпки и винты»), тянущиеся по стволу снизу вверх:
1. Подбирают частицы пыли, грунта и влаги у земли и поднимают их в атмосферу,
   формируя пылевое облако вокруг торнадо (с реальным центробежным выбросом
   наружу от оси — сигнатурой «глаза слабого эха», WEH).
2. Повышают эффективную вязкость смеси ν_eff(r, z) (аналог суспензионной поправки
   по концентрации частиц) и создают направленную вверх подъёмную силу F_lift(r, z).
3. Перераспределяют давление вверх δp_lift(r, z) и утончают нижнюю часть ствола
   r_c_thinned(z) у земли за счёт оттока массы и импульса вверх.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
import numpy as np
from .config import ControlVector
from .cone_profile import r_c_profile


@dataclass(frozen=True)
class DebrisLiftConfig:
    """Параметры подъёма частиц, вязкости и утончения ствола."""

    nu_air_m2s: float = 1.5e-5            # кинематическая вязкость чистого воздуха (м²/с)
    nu_turb_base_m2s: float = 12.0        # базовая турбулентная вязкость (м²/с)
    einstein_viscosity_coeff: float = 2.5 # классический множитель Эйнштейна для суспензий
    dust_loading_scale: float = 0.35      # характерная объёмная/массовая загрузка пылью
    lift_force_max_ms2: float = 1.8       # макс. подъёмное ускорение от игл-винтов (м/с²)
    pressure_lift_pa: float = 260.0       # масштаб перераспределения давления вверх (Па)
    throat_thinning_frac: float = 0.28    # доля утончения ствола у земли ∈ [0, 0.6)
    throat_thinning_h_m: float = 220.0    # высота, на которой проявляется утончение (м)
    weh_inner_clear_frac: float = 0.55    # доля радиуса ядра с центробежным «глазом» WEH


def compute_rivet_lift_profiles(
    r_1d: np.ndarray,
    z_1d: np.ndarray,
    cfg: ControlVector,
    dcfg: DebrisLiftConfig | None = None,
) -> dict:
    """Вычисляет 2D-поля пылевого облака, вязкости, подъёмной силы, давления и утончения ствола."""
    if dcfg is None:
        dcfg = DebrisLiftConfig()

    R, Z = np.meshgrid(r_1d, z_1d)
    rc_orig = r_c_profile(z_1d, cfg)

    # 1. Утончение ствола внизу: сильнее всего у земли, сходит на нет к верху конуса
    thin_factor = 1.0 - dcfg.throat_thinning_frac * np.exp(-np.maximum(z_1d, 0.0) / max(dcfg.throat_thinning_h_m, 1.0))
    rc_thinned = rc_orig * thin_factor
    RC_THIN = np.broadcast_to(rc_thinned[:, None], R.shape)

    # 2. Активность игл-«заклёпок/винтов» по высоте: подъём снизу вверх
    z_norm = np.clip(z_1d / max(cfg.z_top_m, 1.0), 0.0, 1.0)
    rivet_activity_z = (0.45 + 0.55 * np.exp(-z_norm / 0.55)) * np.sin(math.pi * np.clip(0.15 + 0.8 * z_norm, 0.0, 1.0))
    rivet_activity_z = np.clip(rivet_activity_z, 0.0, 1.0)

    # 3. Пылевое облако C_dust(r, z):
    # - у земли подбор частиц начинается на кромке тонкого ствола
    # - по мере подъёма облако расширяется наружу
    # - в самом центре (r < weh_inner_clear_frac * r_c) центробежная сила очищает ось (WEH)
    r_ring = RC_THIN * (1.15 + 0.55 * (Z / max(cfg.z_top_m, 1.0)))
    ring_width = np.maximum(0.45 * RC_THIN, 16.0)
    radial_ring = np.exp(-0.5 * ((R - r_ring) / ring_width) ** 2)
    # Центробежное прояснение в самом центре («глаз слабого эха», WEH)
    weh_clear = 1.0 - 0.82 * np.exp(-0.5 * (R / np.maximum(dcfg.weh_inner_clear_frac * RC_THIN, 8.0)) ** 2)
    # Подъём вверх с сохранением пылевого шлейфа в атмосфере
    vertical_plume = 0.35 + 0.65 * np.exp(-Z / (0.85 * max(cfg.z_top_m, 1.0)))
    c_dust = dcfg.dust_loading_scale * radial_ring * weh_clear * vertical_plume

    # 4. Эффективная вязкость смеси ν_eff(r, z): растёт там, где подняты частицы
    nu_eff = (dcfg.nu_air_m2s + dcfg.nu_turb_base_m2s) * (1.0 + dcfg.einstein_viscosity_coeff * c_dust)

    # 5. Направленная вверх подъёмная сила (ускорение) от винтов-заклёпок
    F_lift = dcfg.lift_force_max_ms2 * rivet_activity_z[:, None] * np.exp(
        -0.5 * ((R - RC_THIN) / np.maximum(0.7 * RC_THIN, 15.0)) ** 2
    )

    # 6. Перераспределение давления вверх δp_lift(r, z):
    # - у земли (утончение горла) давление дополнительно проседает (< 0)
    # - выше по стволу (подъём массы и импульса) формируется компенсирующий подъём (> 0)
    vertical_dipole = np.tanh((z_norm - 0.38) / 0.25)
    dp_lift = dcfg.pressure_lift_pa * vertical_dipole[:, None] * np.exp(
        -((R / np.maximum(1.3 * RC_THIN, 20.0)) ** 2)
    )

    # Диагностика «глаза слабого эха» (WEH) на средней высоте z ~ 0.3 * z_top
    k_mid = int(0.3 * (len(z_1d) - 1))
    dust_axis = float(c_dust[k_mid, 0])
    dust_ring_peak = float(np.max(c_dust[k_mid, :]))
    weh_ratio = dust_axis / max(dust_ring_peak, 1e-12)

    return {
        "R": R,
        "Z": Z,
        "r_c_orig_z": rc_orig,
        "r_c_thinned_z": rc_thinned,
        "rivet_activity_z": rivet_activity_z,
        "c_dust": c_dust,
        "nu_eff": nu_eff,
        "nu_eff_z_mean": np.mean(nu_eff, axis=1),
        "F_lift": F_lift,
        "F_lift_z_max": np.max(F_lift, axis=1),
        "dp_lift": dp_lift,
        "dp_lift_axis_z": dp_lift[:, 0],
        "metrics": {
            "r_c_ground_orig_m": float(rc_orig[0]),
            "r_c_ground_thinned_m": float(rc_thinned[0]),
            "throat_thinning_pct": float(100.0 * (1.0 - rc_thinned[0] / max(rc_orig[0], 1e-12))),
            "nu_base_m2s": float(dcfg.nu_air_m2s + dcfg.nu_turb_base_m2s),
            "nu_eff_max_m2s": float(np.max(nu_eff)),
            "nu_increase_pct": float(100.0 * (np.max(nu_eff) / (dcfg.nu_air_m2s + dcfg.nu_turb_base_m2s) - 1.0)),
            "F_lift_max_ms2": float(np.max(F_lift)),
            "dp_lift_ground_pa": float(dp_lift[0, 0]),
            "dp_lift_top_pa": float(dp_lift[-1, 0]),
            "weh_axis_to_ring_ratio": weh_ratio,
            "dust_cloud_upper_mean": float(np.mean(c_dust[z_1d > 0.6 * cfg.z_top_m, :])),
        },
    }
