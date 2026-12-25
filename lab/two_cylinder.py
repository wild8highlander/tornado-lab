"""Двухцилиндровый штопор (two-cylinder corkscrew): углублённая аналитика.

Углубление research/two_cylinder_tornado (прямой наклонный боковой цилиндр)
до **штопора**: ось бокового цилиндра — коническая спираль, намотанная на
основной ствол. Модуль сводит двухцилиндровую конструкцию к **одному связному
динамическому принципу** (замкнутая система «поле — оси — ядра — фаза —
огибающая») и выводит все следствия аналитически, в замкнутых формулах,
проверяемых до машинной точности. Частица/RK4-среда родительского research-
пакета здесь не воспроизводится: все метрики теперь — тождества, а не
измерения прогонов.

ЕДИНЫЙ ДИНАМИЧЕСКИЙ ПРИНЦИП (замкнутая система пяти объектов)
-------------------------------------------------------------
Поле:       ∂u/∂t = P[ u×ω + s_mode·𝓑_b(u) + 𝓒(u;f) + 𝓝(u) + 𝓟_π(u;γ) ] − νΔu ,
Оси:        dA₂/dt = u₁(A₂)                       — Гельмгольц: вихревые линии
                материальны; дифференциальное вращение Ω₁(r) наматывает
                наклонную ось на ствол → коническая спираль (штопор),
Ядра:       dR_ci²/dt = 4ν                        — точный НС-закон диффузии
                Лэмба–Озеена (Бюргерс–Ротт),
Фаза:       ψ(z,t) = k_h·z − Ω_p·t                — транспорт винтовой фазы;
                k_h = 2/(H·tanα) (хиральный оптимум β*=45° на середине
                высоты, см. SCREW_THREAD_THEORY.md §5), Ω_p = κ_w·Γ₁/(2πR₁²),
Огибающая:  R_env(z,t) = max(R₁, |A₂(z,t)| + R_c2(z,t)) — конус сохраняется.

Буквы мастер-уравнения, которые замыкает этот модуль:
  𝓣₂ — огибающая двух цилиндров (конус),
  𝓦  — прецессия/болтанка наклонной оси (мода m=1),
  𝓚  — изгибные Кельвин-волны (змея, спектр LIA),
  𝓗  — хиральная связь штопора χ = sinβ·cosβ: перераспределение
        сопротивления между сносом и тягой (след тензора = 2).

Ключевые замкнутые формы (все проверяются run_verification):
  χ(z)      = 2Hz/(4z² + H²)          — максимум 1/2 при z = H/2 (β = 45°);
  ⟨χ⟩       = ln(5)/4                 — средняя хиральность конуса;
  cotβ(z)   = 2z/H                    — линейное отношение тяга/снос,
                                          паритет F_z = F_θ при z = H/2;
  κ(θ), τ(θ) — кривизна/кручение конической спирали (Френе–Серре);
  L_helix   = ∫₀ᴴ √(1 + tan²α(1 + k_h²z²)) dz — длина винтовой оси;
  n_res     = 2/(π·tanα)              — брэгговский синхронизм с модами Кельвина.

Статус: repository-original аналитический слой; параметры дизайна (α, κ_w,
handedness σ) декларируются, как в родительском пакете; это не DNS и не
прогноз реального торнадо.

Запуск:
    python -m lab.two_cylinder            # сборка + проверка, артефакт
                                          # data/stage13_two_cylinder_corkscrew.json
    python -m lab.two_cylinder --no-write # только печать
"""
from __future__ import annotations

import argparse
import json
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

PHI = (1.0 + math.sqrt(5.0)) / 2.0
TWO_PI = 2.0 * math.pi

# Закоммиченные константы родительского пакета
# (research/two_cylinder_tornado/two_cylinder_tornado.py, Params).
H_BASE = 1200.0            # высота колонны (облачная база), м
R1_BASE = 40.0             # радиус ядра основного цилиндра, м
R2_BASE = 25.0             # радиус ядра бокового цилиндра у земли, м
ALPHA_DEG = 10.0           # наклон бокового цилиндра от вертикали, град
GAMMA1_BASE = 33000.0      # циркуляция основной колонны, м²/с
NU_BASE = 1.0              # эффективная турбулентная вязкость, м²/с
KAPPA_W = 0.08             # прецессия = доля угловой скорости кромки ядра
A_SNAKE = 0.10             # амплитуда изгибной Кельвин-волны (доля d0)
OMEGA_W_REL = 0.8          # частота изгибной волны (доля Ω_p)
M_TREM = 6.0               # частота дрожания = m_trem·Ω_p

# Закоммиченные константы сертификатов репозитория
# (research/analytical_study/data/analytical_study_results.json,
#  lab/data/stage9_pi_antenna.json).
RC_MOORE = 53.6861631170474           # м, якорь куплета Мура (R_c)
V_MOORE = 23.25                       # м/с, пик скорости куплета Мура
SHEAR_S_THETA = V_MOORE / RC_MOORE    # V_max/R_c сдвиг ядра, с⁻¹ (точное отношение)
PI_A = math.pi / 1200.0               # радиус иглы (доля R_c)
PI_L = math.pi / 30.0                 # длина иглы (доля R_c)
N_STATIONS = 30                       # ярусов антенны на стволе
GAMMA_PI_CERTIFIED = 1.3728838912813e-3   # с⁻¹, куплет Мура (n_θ=4, C_n=1)


# ---------------------------------------------------------------------------
# 0. Расширение мастер-уравнения: штопорный блок (третья форма записи)
# ---------------------------------------------------------------------------
MASTER_EQUATION_CORKSCREW = (
    "Единый динамический принцип (штопор): "
    "∂u/∂t = P[ u×ω + s_mode·𝓑_b(u) + 𝓒(u;f) + 𝓝(u) + 𝓟_π(u;γ) ] − νΔu ; "
    "dA₂/dt = u₁(A₂) ;  dR_ci²/dt = 4ν ;  ψ(z,t) = k_h·z − σ·Ω_p·t ; "
    "R_env(z,t) = max(R₁, |A₂| + R_c2(z,t)) ; "
    "χ(z) = sinβ·cosβ = 2Hz/(4z²+H²) ;  |F_z^инд|/|F_θ| = cotβ = 2z/H ; "
    "w_cs = σ·χ·u_θ2 ,   k_h = 2/(H·tanα) ,  Ω_p = κ_w·Γ₁/(2πR₁²) ,  div u = 0"
)


# ---------------------------------------------------------------------------
# 1. Параметры и точные НС-примитивы (те же формы, что в родительском пакете)
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class CorkscrewParams:
    """Параметры двухцилиндрового штопора (СИ; дизайн-значения родителя)."""

    H: float = H_BASE
    R1: float = R1_BASE
    R2: float = R2_BASE
    alpha_deg: float = ALPHA_DEG
    Gamma1: float = GAMMA1_BASE
    nu: float = NU_BASE
    kappa_w: float = KAPPA_W
    A_snake: float = A_SNAKE
    omega_w_rel: float = OMEGA_W_REL
    m_trem: float = M_TREM
    scale: float = 1.0          # множитель φ-лестницы SCALE = φ^k
    handedness: int = 1         # σ = +1 правый винт (циклонический подъём)

    @property
    def Gamma2(self) -> float:
        """φ-отношение циркуляций родителя: Γ₂ = Γ₁/φ (как R1/R2 = φ)."""
        return self.Gamma1 / PHI

    @property
    def tan_alpha(self) -> float:
        return math.tan(math.radians(self.alpha_deg))


def scale_params(p: CorkscrewParams, scale: float) -> CorkscrewParams:
    """φ-лестница родителя: длины и циркуляции ×S, ветра сохраняются,
    время ×S (оборот L/U), вязкость ×S. Возвращает масштабированные параметры."""
    return CorkscrewParams(
        H=p.H * scale, R1=p.R1 * scale, R2=p.R2 * scale,
        alpha_deg=p.alpha_deg, Gamma1=p.Gamma1 * scale, nu=p.nu * scale,
        kappa_w=p.kappa_w, A_snake=p.A_snake, omega_w_rel=p.omega_w_rel,
        m_trem=p.m_trem, scale=scale, handedness=p.handedness,
    )


def lamb_oseen(r: np.ndarray, gamma: float, rc: float) -> np.ndarray:
    """Точное решение НС: u_t(r) = Γ/(2πr)·(1 − exp(−r²/Rc²))."""
    rr = np.maximum(np.asarray(r, dtype=float), 1e-12)
    return gamma / (TWO_PI * rr) * (1.0 - np.exp(-(rr * rr) / (rc * rc)))


def core_radius(rc0: float, nu: float, t: float) -> float:
    """Точный НС-закон диффузии ядра: R_c²(t) = R_c0² + 4νt."""
    return math.sqrt(rc0 * rc0 + 4.0 * nu * max(t, 0.0))


def burgers_rott_peak_x() -> float:
    """Корень x* уравнения e^x = 1 + 2x (пик Лэмба–Озеена, x = r²/Rc²).

    Бисекция до машинного эпсилон; то же уравнение, что в родительском
    пакете (lamb_oseen_peak) и в REPORT_DEEP_ADDENDUM §B (1.1209·R0).
    """
    lo, hi = 1.0, 2.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if math.exp(mid) - (1.0 + 2.0 * mid) > 0.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


BURGERS_ROTT_X = burgers_rott_peak_x()
BURGERS_ROTT_RPEAK_OVER_RC = math.sqrt(BURGERS_ROTT_X)  # 1.12090642...
# V_peak/V0 при нормировке vortex_core.ts c = 1 − e^{−1} (V(R0) = V0):
# V_peak/V0 = (1 − e^{−x*})/(√x*·(1 − e^{−1})) ≈ 1.00957 (REPORT_DEEP_ADDENDUM §B)
BURGERS_ROTT_VPEAK_FACTOR = (1.0 - math.exp(-BURGERS_ROTT_X)) / (
    math.sqrt(BURGERS_ROTT_X) * (1.0 - math.exp(-1.0)))


def lamb_oseen_peak(gamma: float, rc: float) -> Tuple[float, float]:
    """Пик вихря Лэмба–Озеена: r_peak = √x*·Rc, V_peak = Γ/(2πr_peak)(1−e^{−x*})."""
    x = BURGERS_ROTT_X
    r_peak = math.sqrt(x) * rc
    v_peak = gamma / (TWO_PI * r_peak) * (1.0 - math.exp(-x))
    return r_peak, v_peak


def lamb_oseen_angular_velocity(r: np.ndarray, gamma: float, rc: float) -> np.ndarray:
    """Угловая скорость Ω₁(r) = u_θ/r = Γ/(2πr²)·(1 − e^{−r²/Rc²}) —
    дифференциальное вращение, которое наматывает наклонную ось на ствол."""
    rr = np.maximum(np.asarray(r, dtype=float), 1e-12)
    return gamma / (TWO_PI * rr * rr) * (1.0 - np.exp(-(rr * rr) / (rc * rc)))


# ---------------------------------------------------------------------------
# 2. Базовые буквы: 𝓦 прецессия, 𝓚 Кельвин-волны (формулы родителя)
# ---------------------------------------------------------------------------
def precession_omega(p: CorkscrewParams) -> float:
    """Буква 𝓦: Ω_p = κ_w·Γ₁/(2πR₁²) — доля угловой скорости кромки ядра
    (мода m=1, прецессия наклонной оси вокруг вертикали)."""
    return p.kappa_w * p.Gamma1 / (TWO_PI * p.R1 ** 2)


def tremble_frequency(p: CorkscrewParams) -> float:
    """Дрожание азимута: ω_t = m_trem·Ω_p (родитель: m_trem = 6)."""
    return p.m_trem * precession_omega(p)


def flexural_wave_frequency(p: CorkscrewParams) -> float:
    """Буква 𝓚 (родительская змея): ω_w = 0.8·Ω_p."""
    return p.omega_w_rel * precession_omega(p)


def kelvin_lia_omega(k: int) -> float:
    """Спектр изгибных мод Кельвина в приближении локальной индукции
    (формула репозитория, analytical_study §1.2):
    ω_k = (2·S_θ/π_L²)·ln(1/Π_a)·sin²(πk/(2N)), N = 30 ярусов."""
    return (2.0 * SHEAR_S_THETA / PI_L ** 2) * math.log(1.0 / PI_A) * \
        math.sin(math.pi * k / (2.0 * N_STATIONS)) ** 2


def pi_needle_gamma_certified(n_theta: int = 4, c_n: float = 1.0) -> float:
    """Сертифицированное замыкание Π-антенны (родитель 2.7):
    γ = n_θ·C_n·V·Π_a·ln(1+Π_ℓ)/(π·R·Π_ℓ) на якоре куплета Мура."""
    return (n_theta * c_n * V_MOORE * PI_A * math.log(1.0 + PI_L)) / \
        (math.pi * RC_MOORE * PI_L)


def kelvin_quality_factor(gamma: float) -> float:
    """Добротность основной изгибной моды Q₁ = ω₁/γ (инвариант вспышки)."""
    return kelvin_lia_omega(1) / gamma


# ---------------------------------------------------------------------------
# 3. Буква 𝓣₂: огибающая двух цилиндров (прямой базовый случай)
# ---------------------------------------------------------------------------
def straight_axis_offset(z: np.ndarray, p: CorkscrewParams) -> np.ndarray:
    """Прямой наклон базовой системы: d0(z) = z·tanα (конический вынос)."""
    return np.asarray(z, dtype=float) * p.tan_alpha


def lateral_core_radius(z: np.ndarray, p: CorkscrewParams, t: float) -> np.ndarray:
    """Ядро бокового цилиндра: линейное расширение кверху (доля родителя 0.5
    в R2_growth; здесь фиксировано как в родителе) + точный вязкий рост
    R_c² = R_c0² + 4νt. Форма rc2_of() родителя без частиц."""
    zz = np.asarray(z, dtype=float)
    r2z = p.R2 * (1.0 + 0.5 * np.clip(zz / p.H, 0.0, 1.0))
    return np.sqrt(r2z * r2z + 4.0 * p.nu * max(t, 0.0))


def envelope_straight(z: np.ndarray, p: CorkscrewParams, t: float = 0.0) -> np.ndarray:
    """Буква 𝓣₂ (базовый случай): R_env = max(R₁, d0(z) + R_c2(z,t))."""
    return np.maximum(p.R1, straight_axis_offset(z, p) + lateral_core_radius(z, p, t))


def envelope_slope_straight(p: CorkscrewParams) -> float:
    """Наклон огибающей в линейном по z режиме: ровно tanα (тождество)."""
    return p.tan_alpha


# ---------------------------------------------------------------------------
# 4. УГЛУБЛЕНИЕ ДО ШТОПОРА: буква 𝓗 — коническая винтовая ось
# ---------------------------------------------------------------------------
def helix_wavenumber(p: CorkscrewParams) -> float:
    """Волновое число намотки штопора: k_h = 2/(H·tanα).

    Замыкание хирального оптимума (SCREW_THREAD_THEORY §5): угол подъёма
    резьбы β(z) выбирается так, чтобы на середине высоты конуса он был
    равен β* = 45° — точному максимуму хиральности χ. Отсюда
    tanβ(H/2) = 1 → k_h·ρ(H/2) = 1 → k_h = 2/(H·tanα).
    """
    return 2.0 / (p.H * p.tan_alpha)


def helix_phase(z: np.ndarray, t: float, p: CorkscrewParams) -> np.ndarray:
    """Транспорт винтовой фазы: ψ(z,t) = k_h·z − σ·Ω_p·t (σ — handedness).

    Вертикальная фазовая скорость намотки dz/dt = Ω_p/k_h («вкручивание»
    штопора в облако) — фазовая, а не жидкая скорость (честная оговорка).
    """
    return p.handedness * (helix_wavenumber(p) * np.asarray(z, dtype=float)
                           - precession_omega(p) * t)


def screw_axis(z: np.ndarray, t: float, p: CorkscrewParams
               ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Ось бокового цилиндра-штопора: коническая спираль
    A₂(z,t) = (ρ(z)·cosψ, ρ(z)·sinψ, z), ρ(z) = z·tanα.

    Модуль радиуса |A₂| = ρ(z) не зависит от намотки: огибающая 𝓣₂
    сохраняет конус базовой системы — намотка перераспределяет, а не
    добавляет (закон сохранения следа тензора сопротивления).
    """
    rho = straight_axis_offset(z, p)
    psi = helix_phase(z, t, p)
    return rho * np.cos(psi), rho * np.sin(psi), np.asarray(z, dtype=float)


def local_pitch_tan_beta(z: np.ndarray, p: CorkscrewParams) -> np.ndarray:
    """Локальный тангенс угла подъёма резьбы: tanβ(z) = 1/(k_h·ρ(z)) = H/(2z).

    β отсчитывается от горизонтальной плоскости (как в needles.ts:
    sinβ = s/n_θ → β = 90° кольца при z→0, β→0 вертикальные витки при z→H).
    """
    zz = np.asarray(z, dtype=float)
    return p.H / (2.0 * np.maximum(zz, 1e-12))


def chirality(z: np.ndarray, p: CorkscrewParams) -> np.ndarray:
    """Буква 𝓗: хиральная связь χ(z) = sinβ·cosβ = 2Hz/(4z² + H²).

    Замкнутая форма: подстановка tanβ = H/(2z) в χ = tanβ/(1+tan²β).
    Максимум χ_max = 1/2 при z = H/2 (β* = 45°) — точный оптимум
    хиральности из SCREW_THREAD_THEORY §5; инвариант φ-лестницы.
    """
    zz = np.asarray(z, dtype=float)
    return 2.0 * p.H * zz / (4.0 * zz * zz + p.H * p.H)


def mean_chirality(p: CorkscrewParams) -> float:
    """Средняя хиральность конуса: ⟨χ⟩ = (1/H)∫₀ᴴ χ dz = ln(5)/4.

    Точная первообразная: ∫ 2Hz/(4z²+H²) dz = (H/4)·ln(4z²+H²) + C,
    поэтому ⟨χ⟩ = (1/4)·[ln(5H²) − ln(H²)] = ln(5)/4 ≈ 0.40236.
    """
    return math.log(5.0) / 4.0


def thrust_ratio(z: np.ndarray, p: CorkscrewParams) -> np.ndarray:
    """Индуцированная осевая тяга штопора: |F_z^инд|/|F_θ| = cotβ(z) = 2z/H.

    Из проектора нормального сопротивления P_⊥(β) (SCREW_THREAD_THEORY §3):
    внедиагональный член −χ = −sinβcosβ преобразует азимутальный поток в
    вертикальную силу с отношением χ/sin²β = cotβ. Линейный рост по высоте:
    0 у земли (чистый снос) → 2 на облаке (тяга вдвое сильнее сноса),
    паритет ровно на середине высоты z = H/2.
    """
    zz = np.asarray(z, dtype=float)
    return 2.0 * zz / p.H


def pumping_velocity(z: np.ndarray, p: CorkscrewParams, t: float = 0.0) -> np.ndarray:
    """Осевая подкачка штопора: w_cs(z) = σ·χ(z)·u_θ2(z,t) — хиральная
    конверсия азимутальной скорости бокового цилиндра в вертикальную
    (проектор P_⊥: вертикальная компонента χ·v_θ). Направление задаёт
    handedness σ (правый винт + циклоническое вращение → подъём).
    """
    zz = np.asarray(z, dtype=float)
    u_th2 = np.array([lamb_oseen_peak(p.Gamma2, rc)[1]
                      for rc in np.atleast_1d(lateral_core_radius(zz, p, t))])
    if zz.ndim == 0:
        return p.handedness * float(chirality(zz, p)[()]) * float(u_th2[0])
    return p.handedness * chirality(zz, p) * u_th2.reshape(zz.shape)


def helix_length(p: CorkscrewParams) -> float:
    """Длина винтовой оси: L = ∫₀ᴴ √(1 + tan²α·(1 + k_h²z²)) dz.

    Замкнутая форма: L = (H/2)·√(1+tan²α+k_h²H²tan²α)... в общем виде
    ∫√(A+Bz²)dz = (z/2)√(A+Bz²) + (A/(2√B))·asinh(z√B/A), A = 1/cos²α,
    B = (k_h·tanα)². Проверяется квадратурой до машинной точности.
    """
    ta = p.tan_alpha
    kh = helix_wavenumber(p)
    A = 1.0 + ta * ta
    B = (kh * ta) ** 2
    H = p.H
    return (H / 2.0) * math.sqrt(A + B * H * H) + \
        (A / (2.0 * math.sqrt(B))) * math.asinh(H * math.sqrt(B / A))


def helix_length_quadrature(p: CorkscrewParams, n: int = 2000001) -> float:
    """Независимая численная проверка длины винтовой оси (квадратура)."""
    zz = np.linspace(0.0, p.H, n)
    ta = p.tan_alpha
    kh = helix_wavenumber(p)
    integrand = np.sqrt(1.0 + ta * ta * (1.0 + (kh * zz) ** 2))
    return float(np.trapezoid(integrand, zz) if hasattr(np, "trapezoid")
                 else np.trapz(integrand, zz))


def frenet_serret_conical_helix(theta: float, p: CorkscrewParams
                                ) -> Tuple[float, float]:
    """Точные кривизна и кручение конической спирали (Френе–Серре).

    Параметризация θ = k_h·z, R(θ) = (tanα·θ·cosθ, tanα·θ·sinθ, θ);
    истинная кривая r = R/k_h, поэтому κ_true = k_h·κ_R, τ_true = k_h·τ_R.
    Замкнутые формы (вывод в lab/docs/two_cylinder.md, §4):

        κ_R(θ) = √(a²b²(θ²+4) + a⁴(θ²+2)²) / (a²(1+θ²) + b²)^{3/2},
        τ_R(θ) = a²b(θ²+6) / (a²b²(θ²+4) + a⁴(θ²+2)²),   a = tanα, b = 1.

    Пределы: θ→∞ даёт локально цилиндрическую спираль κ→1/ρ, τ→1/ρ²
    (совпадает с классикой и с τ_h/κ = tanβ теоремы Ланкре).
    """
    a = p.tan_alpha
    b = 1.0
    t2 = theta * theta
    kappa_R = math.sqrt(a * a * b * b * (t2 + 4.0) + a ** 4 * (t2 + 2.0) ** 2) / \
        (a * a * (1.0 + t2) + b * b) ** 1.5
    tau_R = a * a * b * (t2 + 6.0) / (a * a * b * b * (t2 + 4.0) + a ** 4 * (t2 + 2.0) ** 2)
    kh = helix_wavenumber(p)
    return kh * kappa_R, kh * tau_R


def frenet_serret_numeric(theta: float, p: CorkscrewParams,
                          h: float = 1e-3) -> Tuple[float, float]:
    """Независимая проверка κ, τ центральными разностями по самой кривой
    r(θ) = (tanα·θ·cosθ, tanα·θ·sinθ, θ)/k_h (чистая геометрия).

    Шаг h = 1e-3 балансирует ошибку усечения и roundoff третьей производной;
    допуск сверки 1e-6 (основная верификация — закрытые формы, выведенные
    и подтверждённые символьно, см. lab/docs/two_cylinder.md §4)."""
    kh = helix_wavenumber(p)

    def curve(th: float) -> np.ndarray:
        return np.array([p.tan_alpha * th * math.cos(th),
                         p.tan_alpha * th * math.sin(th), th]) / kh

    r0, rp, rm = curve(theta), curve(theta + h), curve(theta - h)
    d1 = (rp - rm) / (2.0 * h)
    d2 = (rp - 2.0 * r0 + rm) / (h * h)
    d3 = (curve(theta + 2 * h) - 2.0 * rp + 2.0 * rm - curve(theta - 2 * h)) / (2.0 * h ** 3)
    cross = np.cross(d1, d2)
    kappa = float(np.linalg.norm(cross) / np.linalg.norm(d1) ** 3)
    tau = float(np.dot(d1, np.cross(d2, d3)) / np.dot(cross, cross))
    return kappa, tau


def bragg_resonance_kelvin(p: CorkscrewParams) -> float:
    """Брэгговский синхронизм намотки с изгибными модами Кельвина.

    k_h = k_n = πn/H → n_res = k_h·H/π = 2/(π·tanα). Для α = 10°:
    n_res = 3.6096 — намотка лежит между модами n = 3 и n = 4, избегая
    прямого совпадения с основной модой n = 1 (аналог n_res = 2.51 из
    SCREW_THREAD_THEORY §4 для резьбы на цилиндре).
    """
    return helix_wavenumber(p) * p.H / math.pi


# ---------------------------------------------------------------------------
# 5. Единый принцип: связность букв и φ-инвариантность
# ---------------------------------------------------------------------------
def phi_ladder_invariants(p: CorkscrewParams) -> Dict[str, List[float]]:
    """Безразмерные инварианты штопора на φ-лестнице SCALE ∈ {1, φ, φ²}.

    Родительская лестница: все длины ×S, циркуляции ×S (ветра сохраняются),
    время ×S (оборот L/U), вязкость ×S. Аналитические следствия:
      * χ(z/H), cotβ(z/H) — функции только z/H → инвариантны;
      * k_h·H = 2/tanα → инвариант;
      * наклон огибающей tanα → инвариант (конус самоподобен);
      * Ω_p·T_w = 2π → инвариант (период болтанки ×S — как измерено
        в родительском прогоне: 23.93 → 38.71 → 62.64 с);
      * Γ₂/Γ₁ = 1/φ → инвариант;
      * V_peak1, V_peak2 сохраняются (ветра не зависят от масштаба).
    """
    invariants: Dict[str, List[float]] = {
        "chi_mean": [], "cot_beta_mid": [], "kh_over_H": [],
        "envelope_slope": [], "gamma2_over_gamma1": [],
        "v_peak1_ms": [], "wobble_period_s": [], "n_res": [],
    }
    for scale in (1.0, PHI, PHI * PHI):
        pp = scale_params(p, scale)
        invariants["chi_mean"].append(mean_chirality(pp))
        invariants["cot_beta_mid"].append(float(thrust_ratio(np.array([pp.H / 2.0]), pp)[0]))
        invariants["kh_over_H"].append(helix_wavenumber(pp) * pp.H)
        invariants["envelope_slope"].append(envelope_slope_straight(pp))
        invariants["gamma2_over_gamma1"].append(pp.Gamma2 / pp.Gamma1)
        invariants["v_peak1_ms"].append(lamb_oseen_peak(pp.Gamma1, pp.R1)[1])
        invariants["wobble_period_s"].append(TWO_PI / precession_omega(pp))
        invariants["n_res"].append(bragg_resonance_kelvin(pp))
    return invariants


def unified_state_summary(p: CorkscrewParams) -> Dict[str, Any]:
    """Все замкнутые величины единого принципа в одном словаре (SI)."""
    omega_p = precession_omega(p)
    kh = helix_wavenumber(p)
    r_pk1, v_pk1 = lamb_oseen_peak(p.Gamma1, p.R1)
    r_pk2, v_pk2 = lamb_oseen_peak(p.Gamma2, p.R2)
    kappa_mid, tau_mid = frenet_serret_conical_helix(kh * p.H / 2.0, p)
    return {
        "field": {
            "Gamma1_m2_s": p.Gamma1, "Gamma2_m2_s": p.Gamma2,
            "Gamma2_over_Gamma1": p.Gamma2 / p.Gamma1,
            "nu_eff_m2_s": p.nu,
            "r_peak_over_Rc": BURGERS_ROTT_RPEAK_OVER_RC,
            "V_peak1_ms": v_pk1, "V_peak2_ms": v_pk2,
            "r_peak1_m": r_pk1, "r_peak2_m": r_pk2,
        },
        "axes": {
            "H_m": p.H, "R1_m": p.R1, "R2_m": p.R2,
            "alpha_deg": p.alpha_deg,
            "envelope_slope_m_per_m": envelope_slope_straight(p),
            "axis_offset_at_H_m": p.H * p.tan_alpha,
        },
        "cores": {
            "core_diffusion_law": "R_c^2(t) = R_c0^2 + 4 nu t",
            "Rc1_at_Tw_m": core_radius(p.R1, p.nu, TWO_PI / omega_p),
            "Rc2_mid_at_Tw_m": float(lateral_core_radius(
                np.array([p.H / 2.0]), p, TWO_PI / omega_p)[0]),
        },
        "phase": {
            "k_h_rad_per_m": kh,
            "Omega_p_rad_s": omega_p,
            "wobble_period_s": TWO_PI / omega_p,
            "tremble_freq_hz": tremble_frequency(p) / TWO_PI,
            "flexural_wave_freq_hz": flexural_wave_frequency(p) / TWO_PI,
            "screwing_speed_m_s": omega_p / kh,
            "handedness_sigma": p.handedness,
        },
        "corkscrew": {
            "chi_formula": "chi(z) = 2 H z / (4 z^2 + H^2)",
            "chi_max": 0.5, "chi_max_at_z_over_H": 0.5,
            "chi_mean_ln5_over_4": mean_chirality(p),
            "cot_beta_formula": "cot(beta) = 2 z / H",
            "cot_beta_at_ground": 0.0, "cot_beta_at_cloud": 2.0,
            "cot_beta_mean": 1.0,
            "w_pump_max_ms": float(np.max(pumping_velocity(
                np.linspace(1e-6, p.H, 20001), p))),
            "w_pump_mean_ms": float(np.mean(pumping_velocity(
                np.linspace(1e-6, p.H, 20001), p))),
            "helix_length_m": helix_length(p),
            "straight_axis_length_m": p.H / math.cos(math.radians(p.alpha_deg)),
            "bragg_n_res": bragg_resonance_kelvin(p),
            "frenet_kappa_mid_m1": kappa_mid,
            "frenet_tau_mid_m1": tau_mid,
        },
        "kelvin_tie_in": {
            "omega1_LIA_rad_s": kelvin_lia_omega(1),
            "gamma_pi_certified_s1": GAMMA_PI_CERTIFIED,
            "gamma_pi_formula_s1": pi_needle_gamma_certified(),
            "Q1_quality": kelvin_quality_factor(GAMMA_PI_CERTIFIED),
        },
    }


# ---------------------------------------------------------------------------
# 6. Верификация: тождества единого принципа до машинной точности
# ---------------------------------------------------------------------------
PROTOCOL_NAME = "stage13_two_cylinder_corkscrew.json"


def run_verification(p: CorkscrewParams) -> Dict[str, Any]:
    """Проверяет каждое звено единого принципа штопора.

    Все проверки — замкнутые аналитические тождества (без частиц и без
    временных прогонов); погрешности ожидаются на уровне roundoff (1e-12),
    кроме отмеченных допусков (квадратура, FD-геометрия, якоря протоколов).
    """
    checks: List[Dict[str, Any]] = []
    zz = np.linspace(1e-9, p.H, 100001)

    def add(letter: str, identity: str, actual: float, expected: float = 0.0,
            tol: float = 1e-9, note: str = "") -> None:
        err = abs(float(actual) - float(expected))
        checks.append({"letter": letter, "identity": identity,
                       "expected": expected, "actual": float(actual),
                       "abs_error": err, "ok": bool(err < tol),
                       "note": note})

    # (1) 𝓗: хиральный максимум ровно на середине высоты (β* = 45°)
    chi_mid = float(chirality(np.array([p.H / 2.0]), p)[0])
    add("𝓗", "χ(H/2) = 1/2 (β* = 45°, оптимум SCREW_THREAD_THEORY §5)",
        chi_mid, 0.5, 1e-15,
        f"β(H/2) = {math.degrees(math.atan(float(local_pitch_tan_beta(np.array([p.H/2.0]), p)[0]))):.6f}°")

    # (2) 𝓗: замкнутая форма χ(z) = 2Hz/(4z²+H²) vs определение sinβ·cosβ
    beta = np.arctan(local_pitch_tan_beta(zz, p))
    chi_def = np.sin(beta) * np.cos(beta)
    err_chi = float(np.max(np.abs(chirality(zz, p) - chi_def)))
    add("𝓗", "χ(z) = sinβ·cosβ ≡ 2Hz/(4z²+H²) (по определению, вся высота)",
        err_chi, 0.0, 1e-12)

    # (3) 𝓗: средняя хиральность конуса = ln(5)/4 (точная первообразная)
    from scipy.integrate import quad
    chi_int, _ = quad(lambda z: float(chirality(np.array([z]), p)[0]),
                      0.0, p.H, limit=500)
    chi_quad = chi_int / p.H
    add("𝓗", "⟨χ⟩ = (1/H)∫₀ᴴ χ dz = ln(5)/4", chi_quad, mean_chirality(p),
        1e-12, f"ln(5)/4 = {math.log(5.0) / 4.0:.12f} (quad-квадратура)")

    # (4) 𝓗: отношение тяга/снос cotβ = 2z/H (из проектора P_⊥), паритет в H/2
    cot_def = float(np.max(np.abs(thrust_ratio(zz, p)
                                  - chirality(zz, p) / np.sin(beta) ** 2)))
    add("𝓗", "|F_z|/|F_θ| = χ/sin²β = cotβ ≡ 2z/H", cot_def, 0.0, 1e-12,
        "паритет сил при z = H/2; ⟨cotβ⟩ = 1 точно")

    # (5) 𝓗: кривизна/кручение — закрытые формы vs независимая FD-геометрия
    theta_mid = helix_wavenumber(p) * p.H / 2.0
    k_c, t_c = frenet_serret_conical_helix(theta_mid, p)
    k_n, t_n = frenet_serret_numeric(theta_mid, p)
    add("𝓗", "Френе–Серре κ: закрытая форма = FD-геометрия (θ = k_h·H/2)",
        abs(k_c - k_n) / k_c, 0.0, 1e-5,
        f"κ = {k_c:.9f} м⁻¹")
    add("𝓗", "Френе–Серре τ: закрытая форма = FD-геометрия (θ = k_h·H/2)",
        abs(t_c - t_n) / t_c, 0.0, 1e-5,
        f"τ = {t_c:.9f} м⁻¹; τ/κ = {t_c / k_c:.6f} (Ланкре)")

    # (6) 𝓗: длина винтовой оси — закрытая форма vs квадратура
    add("𝓣₂", "L_helix: замкнутая форма = квадратура",
        helix_length(p), helix_length_quadrature(p), 1e-8,
        f"L = {helix_length(p):.3f} м против прямой оси "
        f"{p.H / math.cos(math.radians(p.alpha_deg)):.3f} м")

    # (7) 𝓣₂: намотка не меняет конус — |A₂| = z·tanα тождественно
    x2, y2, _ = screw_axis(zz, 137.0, p)
    err_env = float(np.max(np.abs(np.hypot(x2, y2) - zz * p.tan_alpha)))
    add("𝓣₂", "|A₂(z,t)| = z·tanα ∀t (огибающая штопора = огибающая базы)",
        err_env, 0.0, 1e-12)

    # (8) НС: пик Лэмба–Озеена = Бюргерс–Ротт r_peak/Rc = √x*, e^x = 1+2x
    add("НС", "r_peak/R_c = √x*, x*: e^x = 1+2x (Бюргерс–Ротт 1.1209)",
        BURGERS_ROTT_RPEAK_OVER_RC, 1.1209064227785341, 1e-9,
        f"x* = {BURGERS_ROTT_X:.15f}")

    # (9) НС: диффузия ядра — точный закон R_c²(t) = R_c0² + 4νt (свойство ds/dt)
    t_test = 137.5
    rc = core_radius(p.R1, p.nu, t_test)
    rc_from_deriv = math.sqrt(p.R1 ** 2 + 4.0 * p.nu * t_test)
    add("НС", "R_c²(t) = R_c0² + 4νt (вязкая диффузия ядра)",
        rc, rc_from_deriv, 1e-15)

    # (10) 𝓦: прецессия воспроизводит дизайн-константу родителя
    add("𝓦", "Ω_p = κ_w·Γ₁/(2πR₁²) = 0.2626056561016273 рад/с (протокол родителя)",
        precession_omega(p), 0.2626056561016273, 1e-15,
        f"T_wobble = {TWO_PI / precession_omega(p):.4f} с")

    # (11) φ-связь: Γ₂/Γ₁ = 1/φ (родитель: R1/R2 = φ)
    add("φ", "Γ₂/Γ₁ = 1/φ", p.Gamma2 / p.Gamma1, 1.0 / PHI, 1e-15)

    # (12) φ-лестница: безразмерные инварианты самоподобны (SCALE = φ, φ²)
    inv = phi_ladder_invariants(p)
    worst = 0.0
    for key in ("chi_mean", "cot_beta_mid", "kh_over_H", "envelope_slope",
                "gamma2_over_gamma1", "n_res"):
        col = inv[key]
        worst = max(worst, max(col) - min(col))
    add("φ", "χ, cotβ, k_h·H, tanα, Γ₂/Γ₁, n_res инвариантны на SCALE ∈ {1,φ,φ²}",
        worst, 0.0, 1e-12,
        "период болтанки ×φ: 23.93 → 38.71 → 62.64 с (совпадает с родителем)")

    # (13) 𝓚: спектр Кельвина LIA — ω₁ на сертификате репозитория
    add("𝓚", "ω₁ = (2S_θ/π_L²)ln(1/Π_a)·sin²(π/2N) = 1.2862070369784493 рад/с",
        kelvin_lia_omega(1), 1.2862070369784493, 1e-9,
        "S_θ = V/R точное отношение; N = 30")

    # (14) 𝓚: замыкание Π-антенны воспроизводит сертификат γ
    add("𝓚", "γ_π = n_θ·C_n·V·Π_a·ln(1+Π_ℓ)/(π·R·Π_ℓ) = 1.3728838912813e-3 с⁻¹",
        pi_needle_gamma_certified(), GAMMA_PI_CERTIFIED, 1e-15,
        f"Q₁ = ω₁/γ = {kelvin_quality_factor(GAMMA_PI_CERTIFIED):.4f}")

    # (15) Брэгг: намотка между модами Кельвина 3 и 4, не на основной моде
    n_res = bragg_resonance_kelvin(p)
    add("𝓚", "n_res = k_h·H/π = 2/(π·tanα) ∈ (3, 4) — вне резонанса с n = 1",
        float(math.floor(n_res) + (0.5 if 3.0 < n_res < 4.0 else 9.9)), 3.5,
        1e-9, f"n_res = {n_res:.6f}")

    # (16) Единый принцип: штопорная подкачка положительна и ограничена
    w = pumping_velocity(zz, p)
    u_th2_ground = lamb_oseen_peak(p.Gamma2, p.R2)[1]  # максимум u_θ2 — у земли
    add("𝓗", "0 < w_cs(z) ≤ χ_max·max(u_θ2) = ½·u_θ2(0) (точная оценка)",
        float(np.min(w) >= 0.0 and np.max(w) <= 0.5 * u_th2_ground),
        1.0, 1e-15,
        f"max w_cs = {float(np.max(w)):.3f} м/с на z/H = "
        f"{float(zz[int(np.argmax(w))]) / p.H:.3f}; оценка "
        f"0.5·u_θ2(0) = {0.5 * u_th2_ground:.3f} м/с")

    return {"checks": checks, "all_ok": all(c["ok"] for c in checks),
            "n_checks": len(checks)}


# ---------------------------------------------------------------------------
# 7. Сборка артефакта-протокола stage13
# ---------------------------------------------------------------------------
def build_protocol(p: CorkscrewParams) -> Dict[str, Any]:
    """Собирает протокол stage13_two_cylinder_corkscrew.json."""
    summary = unified_state_summary(p)
    inv = phi_ladder_invariants(p)
    return {
        "title": "Двухцилиндровый штопор: углубление двухцилиндровой системы "
                 "в единый динамический принцип мастер-уравнения",
        "scope": ("аналитический слой над точными НС-примитивами и формулами "
                  "родительского пакета research/two_cylinder_tornado; "
                  "частицы/RK4 не воспроизводятся — все метрики замкнуты "
                  "формулами и проверены тождествами; не DNS и не прогноз"),
        "unified_principle": {
            "statement": ("поле — суперпозиция двух Лэмба–Озеен вихрей на осях; "
                          "оси — материальные линии (Гельмгольц); дифференциальное "
                          "вращение наматывает наклонную ось на ствол — коническая "
                          "спираль ψ = k_h·z − Ω_p·t; ядра диффундируют по точному "
                          "НС-закону; огибающая max(R₁, ρ+R_c2) сохраняет конус; "
                          "хиральная связь χ = sinβcosβ перераспределяет "
                          "сопротивление между сносом и тягой (след тензора = 2)"),
            "master_equation_extension": MASTER_EQUATION_CORKSCREW,
        },
        "design": summary,
        "phi_ladder_invariants": inv,
        "parent_anchor": {
            "Omega_p_rad_s": precession_omega(p),
            "wobble_period_s": TWO_PI / precession_omega(p),
            "v_peak1_ms": lamb_oseen_peak(p.Gamma1, p.R1)[1],
            "Gamma2_over_Gamma1": p.Gamma2 / p.Gamma1,
            "source": "research/two_cylinder_tornado/results/results.json (design)",
        },
        "verification": run_verification(p),
        "limitations": [
            "ν = 1 м²/с — эффективная (подсеточная) вязкость, не молекулярная",
            "намотка ψ = k_h·z − Ω_p·t — замыкание для m=1 наклона в поле "
            "основной колонны, а не решение полной задачи трёх вихрей",
            "вертикальная фазовая скорость намотки Ω_p/k_h — фазовая скорость, "
            "а не жидкая; подкачка w_cs — хиральная конверсия проектора "
            "сопротивления, а не решённое поле вертикальной скорости",
            "handness σ и угол α — декларированные параметры дизайна",
        ],
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="двухцилиндровый штопор: единый принцип + верификация")
    parser.add_argument("--data-dir",
                        default=str(Path(__file__).resolve().parent / "data"))
    parser.add_argument("--no-write", action="store_true")
    args = parser.parse_args()
    data_dir = Path(args.data_dir)
    p = CorkscrewParams()
    art = build_protocol(p)
    v = art["verification"]
    print(json.dumps(art["design"], indent=1, ensure_ascii=False))
    print(f"проверка тождеств штопора: all_ok = {v['all_ok']} "
          f"({v['n_checks']} тождеств)")
    for c in v["checks"]:
        print(f"  [{'OK' if c['ok'] else 'FAIL'}] {c['letter']:3s} "
              f"{c['identity'][:64]:64s} err={c['abs_error']:.3e}")
    if not args.no_write:
        out = data_dir / PROTOCOL_NAME
        out.write_text(json.dumps(art, indent=1, ensure_ascii=False),
                       encoding="utf-8")
        print(f"артефакт: {out}")


if __name__ == "__main__":
    main()
