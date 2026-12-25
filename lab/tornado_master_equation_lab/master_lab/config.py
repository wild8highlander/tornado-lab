"""Конфигурация управляющего вектора κ для доработанной мастер-формулы торнадо.

Все параметры вынесены явно, с чётким разделением:
- Аналитические константы репозитория PHI-GYRE (φ, θ_b)
- Физические параметры конического ствола и бокового цилиндра (S_cyl)
- Параметры пронзающего сверху вниз цилиндра (S_pierce) с разнонаправленными потоками
- Гипотетические угловые масштабы закрутки частиц/игл (π/30 и π/1200)
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Tuple


# Аналитические константы из отчёта PHI-GYRE
PHI: float = (1.0 + math.sqrt(5.0)) / 2.0
THETA_B_RAD: float = math.asin(1.0 / (4.0 * math.pi + 2.0 * math.sqrt(3.0)))  # ~3.5765 deg

# Пользовательские угловые масштабы игольных очагов завихрений (гипотезы для проверки)
THETA_NEEDLE_MACRO_RAD: float = math.pi / 30.0     # 6.0 deg ≈ 0.10472 rad
THETA_NEEDLE_MICRO_RAD: float = math.pi / 1200.0   # 0.15 deg ≈ 0.002618 rad


@dataclass(frozen=True)
class ControlVector:
    """Расширенный управляющий вектор κ (таблица 2 отчёта + новые модули)."""

    # --- Базовые параметры PHI-GYRE (таблица 2) ---
    branch: str = "atmospheric_fv"       # "ns" | "atmospheric_fv"
    s_mode: float = 1.0                  # 0 = контроль, 1 = поправка «б»
    theta_gyre_rad: float = THETA_B_RAD  # угол B_θ по умолчанию θ_b
    gain: float = 1.0                    # сила гири g ∈ [0, 1]
    reynolds: float = 1000.0             # Re ∈ [100, 1600] -> ν = 1/Re
    coriolis_f: float = 8.43e-5          # с⁻¹ (SI)
    u_max_ref: float = 30.0              # м/с (базовый максимум скорости у земли)
    rho_s: float = 1.1104                # кг/м³ (OUN 72357, 12 UTC)
    cs_les: float = 0.12                 # константа Смагоринского
    delta_lcl_pa: float = 850.0          # порог перепада давления для конденсации воронки (Па)
    seed_circulations: Tuple[float, float, float, float] = (13.0, 13.0, 21.0, 21.0)
    gate_q: float = 0.5                  # порог гейта поправки «б»
    delta_reg: float = 1e-3              # регуляризатор оси завихренности δ

    # --- Веса трёх игольных классов (нити, субвихри, спирали Кельвина) ---
    w_filament: float = 0.5
    w_subvortex: float = 0.3
    w_kelvin: float = 0.2

    # --- Конический ствол r_c(z) ---
    cone_mode: str = "smooth_tanh"       # "cylinder" | "linear" | "smooth_tanh"
    r0_m: float = 35.0                   # радиус ядра у земли (м)
    alpha_c: float = 0.08                # тангенс полуугла раскрытия конуса
    z_top_m: float = 1200.0              # высота ствола до облачной базы (м)
    z_trans_m: float = 250.0             # высота плавного перехода у земли (м)
    conserve_circulation: bool = True    # Γ(z) = 2π r_c(z) u_max(z) ≈ const

    # --- Оператор бокового цилиндра S_cyl ---
    cyl_enabled: bool = True
    R_cyl_m: float = 220.0               # средний радиус бокового цилиндра (м)
    cyl_thickness_m: float = 55.0        # толщина переходного слоя стенки (м)
    cyl_z_min_m: float = 0.0             # нижняя граница действия (м)
    cyl_z_max_m: float = 950.0           # верхняя граница действия (м)
    u_inflow_ms: float = 14.0            # характерная скорость радиального притока (м/с)
    cyl_swirl_boost: float = 0.35        # коэффициент усиления сдвига/закрутки
    cyl_cone_coupling: float = 0.004     # связь U_in с углом раскрытия конуса

    # --- Пронзающий сверху вниз цилиндр S_pierce (разнонаправленные потоки) ---
    pierce_enabled: bool = True
    R_pierce_m: float = 42.0             # радиус пронзающего нисходящего канала (м)
    w_down_ms: float = -26.0             # нисходящая скорость (с неба к земле, < 0)
    w_up_peak_ms: float = 18.0           # восходящая скорость вокруг канала (> 0)
    pierce_decay_m: float = 900.0        # масштаб проникновения вниз (м)
    pierce_swirl_sign: float = -1.0      # -1 = противоток по закрутке, +1 = сонаправленный

    # --- Параметры параболических игл («заклёпки/винтики») и очагов пыли/капель ---
    n_parabolic_branches: int = 4        # число параболических ветвей
    parabola_a: float = 45.0             # кривизна параболы r(t) = (R_branch - a) + a t²
    needle_core_m: float = 6.0           # радиус ядра вихревой нити a_core (м)
    needle_twist_macro_rad: float = THETA_NEEDLE_MACRO_RAD   # π/30
    needle_twist_micro_rad: float = THETA_NEEDLE_MICRO_RAD   # π/1200
    n_nucleation_sites: int = 24         # число очагов втянутых частиц (пыль/капли/воздух)
    nucleation_strength: float = 0.18    # амплитуда вторичных очагов относительно u_max
    enable_c_hold: bool = False          # по умолчанию ВЫКЛ, чтобы видеть честную невязку

    # --- Служебные параметры сетки ---
    domain_radius_m: float = 350.0
    nr: int = 80
    nz: int = 64
    extra: dict = field(default_factory=dict)

    @property
    def nu(self) -> float:
        return 1.0 / self.reynolds

    @property
    def gamma_0(self) -> float:
        return 2.0 * math.pi * self.r0_m * self.u_max_ref
