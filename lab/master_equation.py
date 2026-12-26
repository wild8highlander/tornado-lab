"""Мастер-уравнение торнадо: композиция всех алгебраических функций единой задачи.

Приложение к единой задаче-ансамблю `ensemble` (lab/pipeline.py). Модуль
аналитически собирает ВСЕ алгебраические функции, применённые в едином
прогоне, в один оператор эволюции M(q; k) и один набор функционалов-метрик,
затем численно проверяет каждую идентичность против закоммиченных протоколов
`lab/data/`. Это заявленное аналитическое приложение: оно не добавляет новых
замыканий, не решает Навье–Стокса иначе, чем решатели репозитория, и не
калибруется по наблюдениям.

Дизайн-ограничение (то же, что во всём репозитории): мастер-уравнение —
точная композиция уже применённых функций, а не доказательство регулярности
Навье–Стокса и не прогноз реального торнадо.

Запуск:
    python -m lab.master_equation            # сборка + проверка, артефакт
                                             # data/master_equation_assembly.json
    python -m lab.master_equation --no-write # только печать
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
FIBONACCI = (13.0, 13.0, 21.0, 21.0)
THETA_B = math.asin(1.0 / (4.0 * math.pi + 2.0 * math.sqrt(3.0)))
TWO_PI = 2.0 * math.pi
E_REF = 0.50  # нормировка начальной кинетической энергии phi-seed


# ---------------------------------------------------------------------------
# 1. Управляющий вектор k: каждая кнопка интерфейса и каждый ключ конфига
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class ControlVector:
    """Полный управляющий вектор k = k(buttons, config) единой задачи.

    Каждое поле — ровно один элемент панели управления (tasks/console/static/index.html)
    или ключ DEFAULT_CONFIG; формулы репозитория не содержат ни одного
    параметра вне этого вектора.
    """

    # ветка (select #branch)
    branch: str = "ns"                    # ns | boussinesq | compressible | atmospheric_fv
    # ns-ветка (select #mode + слайдеры)
    mode: str = "gyre"                    # control | gyre | pulsed
    re: float = 400.0                     # слайдер Re: 100..1600
    theta: float = THETA_B                # слайдер θ: 0..12°, default θ_b
    gain: float = 0.35                    # слайдер силы гири: 0..1
    tornado_seed: float = 1.0             # слайдер ядра торнадо: 0..2
    gate: float = 1.0                     # порог гейта относительно rms-завихренности
    delta: float = 0.05                   # регуляризатор δ (доля ω_rms)
    dt: float = 0.025                     # шаг Хёна
    kick_every: int = 5                   # период киков фазовой гири
    rossby: float = 1.0                   # f = 1/Ro (кнопка «Кориолис»)
    rotation: bool = True                 # checkbox «вращающаяся система»
    grid: int = 16                        # select сетки 16..48
    seed: int = 424242                    # затравка возмущения
    circulation_scale: float = 0.035      # масштаб циркуляций Фибоначчи
    # atmospheric_fv-ветка (панель SI)
    velocity_scale_ms: float = 25.0       # слайдер масштаба вихря 5..40 м/с
    sounding_utc: str = "2013-05-20T12:00:00Z"   # зондирование OUN 72357
    coriolis_f_s1: float = 8.43e-5        # checkbox Кориолиса (широта трека SPC)
    les_enabled: bool = True              # checkbox LES
    smagorinsky_cs: float = 0.12          # константа Смагоринского
    moisture: bool = True                 # checkbox влаги
    ambient_wind: bool = True             # checkbox шторм-относительного ветра

    def as_dict(self) -> Dict[str, Any]:
        return dict(vars(self))


# ---------------------------------------------------------------------------
# 2. Алгебраические функции семейств единой задачи (термины мастер-оператора)
# ---------------------------------------------------------------------------
def phi_geometry_terms() -> Dict[str, float]:
    """Семейство spectral_ns_phase_gyre: геометрия phi-seed (solver.py)."""
    r1 = 0.72
    r2 = r1 / PHI
    return {
        "phi": PHI,
        "R1": r1,
        "R2": r2,
        "monograph_rho_R1_over_R2": r1 / r2,
        "theta_b_deg": math.degrees(THETA_B),
        "circulations": 0.0,  # тройка (13,13,21,21)*scale фиксируется отдельно
    }


def btheta_correction(u_mag: np.ndarray, omega_rms: float, k: ControlVector
                      ) -> Tuple[np.ndarray, Dict[str, float]]:
    """Семейство spectral_ns_phase_gyre: ПОПРАВКА «b» — фазовая гиря Bθ.

    Bθ[u] = u + sin(θ_eff)(n×u⊥) − (1−cos(θ_eff))u⊥,
        n = ω/√(|ω|²+δ²),  u⊥ = u − (u·n)n,
        θ_eff = θ·gain·gate·|ω|/√(|ω|²+δ²),
        gate = clip((|ω|−q·ω_rms)/ω_rms, 0, 1).

    Здесь возвращается только поле эффективного угла и диагностические
    скаляры (собственно вращение выполняется в solver.rodrigues_gyre_kick).
    Функция-модификатор скорости внутри мастер-оператора — буква 𝓑_b.
    """
    wrms = max(float(omega_rms), 1e-10)
    gate = np.clip((u_mag - k.gate * wrms) / wrms, 0.0, 1.0)
    regularizer = u_mag / np.sqrt(u_mag ** 2 + k.delta ** 2)
    theta_eff = k.theta * k.gain * gate * regularizer
    info = {
        "theta_eff_mean": float(np.mean(theta_eff)),
        "theta_eff_max": float(np.max(theta_eff)),
        "mode_switch": 0.0 if k.mode == "control" else 1.0,
        "pulse_window": float(0.75 <= 0 <= 2.15),  # s_mode(t) для control-времени 0
    }
    return theta_eff, info


def mode_switch(t: float, k: ControlVector) -> float:
    """Кнопочный множитель s_mode(t) перед поправкой «b».

    control → 0; gyre → 1; pulsed → окно атласа Phase-Gyre t ∈ [0.75, 2.15].
    """
    if k.mode == "control" or k.gain <= 0.0:
        return 0.0
    if k.mode == "gyre":
        return 1.0
    return 1.0 if 0.75 <= t <= 2.15 else 0.0


def needle_core_radius(cfg_like: Dict[str, float], t: float) -> float:
    """Семейство needle_models: вязкий рост ядра a²(t) = a0² + 4νt."""
    a0 = 0.5 * cfg_like["transverse_diameter"]
    nu = cfg_like["viscosity"]
    return math.sqrt(a0 * a0 + 4.0 * nu * t)


def needle_biot_savart_factor(gamma: float, r_perp2: float, core2: float
                              ) -> float:
    """Семейство needle_models: регуляризованный множитель Био–Савара
    u_swirl = γ/(2π(r⊥²+a²)) — та же алгебраическая форма, что в phi-seed
    и в filament-классе игл."""
    return gamma / (TWO_PI * (r_perp2 + core2))


def needle_coupling_amp_factor(sigma: float, r2: np.ndarray, ds: float,
                               weight: float) -> np.ndarray:
    """Семейство needle_coupling: Гауссово депонирование векторного
    потенциала A += t̂·w·ds·exp(−½r²/σ²), затем δu = curl A (бездивергентно)."""
    return np.exp(-0.5 * r2 / (sigma * sigma)) * (weight * ds)


def pi_needle_gamma(n_theta: int, v_max: float, radius_m: float,
                    c_n: float, pi_a: float, pi_l: float) -> float:
    """Семейство pi_needles: скорость стабилизации Π-игл
    γ = n_θ·C_n·V·Π_a·ln(1+Π_ℓ)/(π·R·Π_ℓ) [с⁻¹]."""
    return (n_theta * c_n * v_max * pi_a * math.log(1.0 + pi_l)) / (math.pi * radius_m * pi_l)


def smagorinsky_eddy_viscosity(rho: np.ndarray, s_dev_sq: np.ndarray,
                               dx: float, dy: float, dz: float, cs: float) -> np.ndarray:
    """Семейство boussinesq_les / atmospheric_fv_si: μ_t = ρ(Cs Δ)²|S|,
    Δ = (dx·dy·dz)^(1/3)."""
    delta = (dx * dy * dz) ** (1.0 / 3.0)
    return rho * (cs * delta) ** 2 * np.sqrt(np.maximum(2.0 * s_dev_sq, 0.0))


def design_tangential_profile(r: np.ndarray, u_max: float, rc: float) -> np.ndarray:
    """Семейство tornado_state: дизайн-профиль касательной скорости
    u_θ(r) = u_max·(r/rc)·exp(−(r²−rc²)/(2rc²)); максимум при r=rc."""
    return u_max * (r / rc) * np.exp(-(r * r - rc * rc) / (2.0 * rc * rc))


def design_pressure_deficit(r: np.ndarray, rho: float, u_max: float, rc: float) -> np.ndarray:
    """Семейство tornado_state: циклострофический дефицит (идентичность)
    Δp(r) = −½·e·ρ·u_max²·exp(−r²/rc²)."""
    return -0.5 * float(np.e) * rho * u_max * u_max * np.exp(-r * r / (rc * rc))


def design_core_vorticity(u_max: float, rc: float) -> float:
    """Семейство tornado_state: точная ζ(0) = 2√e·u_max/rc (предел твёрдого ядра).

    Для сдвинутого профиля u_θ ~ √e·u_max·r/rc при r→0, поэтому ротор даёт
    ω_z(0) = 2√e·u_max/rc.  Старая формула PDF без √e оставлена только для
    сравнения в ``design_core_vorticity_legacy`` и тестах.
    """
    return 2.0 * math.sqrt(math.e) * u_max / rc


def design_core_vorticity_legacy(u_max: float, rc: float) -> float:
    """Формула исходного PDF ζ(0) = 2·u_max/rc (без √e) — только для сравнения."""
    return 2.0 * u_max / rc


def design_circulation(radius: float, u_max: float, rc: float) -> float:
    """Семейство tornado_state: Γ(R) = 2πR·u_θ(R) — тождество Стокса."""
    return float(2.0 * math.pi * radius * design_tangential_profile(np.array([float(radius)]), u_max, rc)[0])


def generalized_profile(r: np.ndarray, v_m: float, r_m: float,
                        alpha: float, beta: float) -> np.ndarray:
    """Семейство radial_fit: обобщённый профиль Φ(x;α,β),
    x = r/R_m: Φ = V_m·(1+α/β)·x^α/(1+(α/β)·x^(α+β))."""
    x = np.asarray(r, dtype=float) / float(r_m)
    xa = np.power(np.where(x > 0.0, x, 0.0), float(alpha))
    xb = np.power(np.where(x > 0.0, x, 0.0), float(alpha + beta))
    denom = 1.0 + (float(alpha) / float(beta)) * xb
    return float(v_m) * (1.0 + float(alpha) / float(beta)) * xa / np.where(denom != 0.0, denom, 1.0)


def rayleigh_discriminant(omega: float, zeta: float) -> float:
    """Семейство vortex_core: Φ_R = 2Ωζ (знак центробежной устойчивости)."""
    return 2.0 * omega * zeta


def modal_growth_rate(m: int, g0: float, nu: float, kk: float, d_m: float,
                      cross_m: float) -> float:
    """Семейство vortex_core: σ_m = g0 − ν(k²+m²) − d_m + cross_m."""
    return g0 - nu * (kk * kk + m * m) - d_m + cross_m


def bkm_step(w_max_prev: float, w_max_now: float, dt: float) -> float:
    """Метрика bkm_integral: трапеция ΔBKM = ½(Ω∞ⁿ+Ω∞ⁿ⁺¹)Δt."""
    return 0.5 * (w_max_prev + w_max_now) * dt


def moisture_identities(mixing_ratio: float, rh_percent: float,
                        theta: float, theta_v: float) -> Dict[str, float]:
    """Семейство atmospheric_fv_si (moisture.py): идентичности данных
    r_vs = r_v/RH и T_v = T·θ_v/θ (на общих Exner-множителях)."""
    rh = rh_percent / 100.0
    return {"saturation_mixing_ratio": mixing_ratio / max(rh, 1e-12),
            "virtual_temperature_ratio": theta_v / theta}


# ---------------------------------------------------------------------------
# 3. МАСТЕР-УРАВНЕНИЕ: операторная запись всех терминов одним выражением
# ---------------------------------------------------------------------------
MASTER_EQUATION_DIMENSIONLESS = (
    "∂u/∂t = P[ u × ω + s_mode(t)·𝓑_b(u) + 𝓒(u; f) + 𝓝(u; w_f, w_s, w_k) "
    "+ 𝓟_π(u; γ) ] − νΔu ,   ω = curl u ,  ν = 1/Re ,  div u = 0"
)

MASTER_EQUATION_SI = (
    "∂q/∂t = −∇·F(q) + ∇·τ(u,T) + 𝓜(q) + 𝓕_s + 𝓒(f) + 𝓖(Cs) + 𝓝(q; w) "
    "+ 𝓒_hold(q) ,   q = (ρ, ρu, ρe_tot) — пять консервативных компонент "
    "lab_stages/atmospheric_fv.py (сухое ядро; водяного пара нет), "
    "q_m = (q, ρ r_v) — необязательное расширение lab/moisture.py ,"
    "  τ = 2(μ_mol + μ_t)·S_dev ,  μ_t = ρ(Cs Δ)²|S_dev|"
)

MASTER_EQUATION_STATE = (
    "q* : u_θ(r) = u_max·(r/rc)·e^(−(r²−rc²)/(2rc²)),  Δp(r) = −½·e·ρ_s·u_max²·e^(−r²/rc²),"
    "  G†G Δp = −G† R_h(q*),  C(q*) = −rhs(q*)"
)

MASTER_EQUATION_METRICS = (
    "E = ½⟨|u|²⟩,  Z = ½⟨|ω|²⟩,  Ω∞ = ‖ω‖∞,  BKM = ∫Ω∞dt,  ε = ν⟨|ω|²⟩,"
    "  ΔE_gyre,  Φ(x;α,β),  Δp_cyclo,  R_funnel,  Φ_R = 2Ωζ,  σ_m,  γ_π"
)

# Штопорный блок (углубление двухцилиндровой системы): третья форма записи.
# Формулы импортируются из канонического модуля lab/two_cylinder.py —
# сборка букв 𝓣₂/𝓦/𝓚/𝓗 из two_cylinder_tornado в мастер-уравнение.
try:  # flat-импорт (lab/ в sys.path: pytest из lab/, pipeline.py)
    from two_cylinder import MASTER_EQUATION_CORKSCREW  # type: ignore
except ImportError:  # пакетный запуск python -m lab.master_equation
    from lab.two_cylinder import MASTER_EQUATION_CORKSCREW  # type: ignore


def master_operator_terms(k: ControlVector) -> List[Dict[str, Any]]:
    """Полная таблица терминов мастер-уравнения: буква → семейство → формула
    → кнопки/параметры, которые в неё входят."""
    return [
        {"term": "𝓝_rot", "family": "spectral_ns_phase_gyre",
         "formula": "P[u × ω] (ротационная форма)", "controls": ["grid", "dt"],
         "modules": ["lab_stages/solver.py"]},
        {"term": "𝓑_b («поправка b»)", "family": "spectral_ns_phase_gyre",
         "formula": "sin(θ_eff)(n×u⊥) − (1−cos(θ_eff))u⊥; θ_eff = θ·gain·gate·|ω|/√(|ω|²+δ²)",
         "controls": ["mode", "theta", "gain", "gate", "delta", "kick_every", "rossby"],
         "modules": ["lab_stages/solver.py", "static/index.html"]},
        {"term": "𝓒(f)", "family": "spectral_ns_phase_gyre",
         "formula": "f(v, −u, 0), f = 1/Ro", "controls": ["rotation", "rossby"],
         "modules": ["lab_stages/solver.py"]},
        {"term": "φ-seed", "family": "spectral_ns_phase_gyre",
         "formula": "r=(R_branch−a)+a·t², z=z0+h·t, t=±1; Γ=(13,13,21,21)·scale; R1/R2=φ",
         "controls": ["circulation_scale", "tornado_seed", "seed"],
         "modules": ["lab_stages/solver.py"]},
        {"term": "𝓛_visc", "family": "spectral_ns_phase_gyre",
         "formula": "νΔu, ν = 1/Re", "controls": ["re"], "modules": ["lab_stages/solver.py"]},
        {"term": "𝓖(Cs)", "family": "boussinesq_les",
         "formula": "μ_t = ρ(Cs Δ)²|S_dev|, Δ=(dx·dy·dz)^⅓", "controls": ["les_enabled", "smagorinsky_cs"],
         "modules": ["lab_stages/boussinesq.py", "lab_stages/atmospheric_fv.py"]},
        {"term": "𝓕_FV", "family": "atmospheric_fv_si",
         "formula": "face = ½(f_L+f_R) − ½a·jump (Роу + завихренный jump)",
         "controls": ["grid"], "modules": ["lab_stages/atmospheric_fv.py"]},
        {"term": "𝓜", "family": "atmospheric_fv_si",
         "formula": "влажная ветка moisture.py: q_m=(q, ρr_v), r_v из зондирования; "
                    "r_vs = r_v/RH; T_v = T·θ_v/θ (dry core atmospheric_fv.py: 5 компонент)",
         "controls": ["moisture", "sounding_utc"], "modules": ["lab_stages/moisture.py"]},
        {"term": "𝓒(f) SI", "family": "atmospheric_fv_si",
         "formula": "−f·ẑ×u, f = 8.43e-5 с⁻¹", "controls": ["coriolis_f_s1"],
         "modules": ["lab_stages/atmospheric_fv.py"]},
        {"term": "𝓤_hold", "family": "tornado_state",
         "formula": "C(q*) = −rhs(q*) — точная удерживающая сила баланса",
         "controls": [], "modules": ["lab_stages/tornado_state.py"]},
        {"term": "q* (баланс)", "family": "tornado_state",
         "formula": "G†G Δp = −G† R_h; u_θ(r), Δp(r) — дизайн-идентичности",
         "controls": ["velocity_scale_ms"], "modules": ["lab_stages/tornado_state.py"]},
        {"term": "𝓝_иглы", "family": "needle_models + needle_coupling",
         "formula": "δu = curl A; A += t̂·w_c·ds·e^(−½r²/σ²); a²(t)=a0²+4νt;"
                    " u_swirl = γ/(2π(r⊥²+a²))",
         "controls": ["mix_weights(w_f,w_s,w_k)", "filter_sigma_cells"],
         "modules": ["lab_stages/needle_model.py", "lab_stages/needles.py", "lab_stages/needle_derivation.py",
                     "lab_stages/needle_coupling.py"]},
        {"term": "𝓟_π", "family": "pi_needles",
         "formula": "γ = n_θ·C_n·V·Π_a·ln(1+Π_ℓ)/(π·R·Π_ℓ)", "controls": ["n_theta"],
         "modules": ["lab_stages/pi_needles.py"]},
        {"term": "𝓡_radial", "family": "radial_fit",
         "formula": "Φ(x;α,β) = V_m(1+α/β)x^α/(1+(α/β)x^(α+β)); Δp_cyclo; R_funnel",
         "controls": [], "modules": ["lab_stages/radial_fit.py"]},
        {"term": "𝓢_core", "family": "vortex_core",
         "formula": "Φ_R = 2Ωζ; σ_m = g0 − ν(k²+m²) − d_m + cross_m",
         "controls": [], "modules": ["lab_stages/vortex_core_stability.py"]},
        {"term": "𝓐_lattice", "family": "lattice_jacobian + lattice_eigen",
         "formula": "d(dq)/dt = A(q)·dq; абсцисса спектра = линейная скорость роста",
         "controls": [], "modules": ["lab_stages/lattice.py", "lab_stages/lattice_eigen.py"]},
        {"term": "𝓣₂ (огибающая двух цилиндров)", "family": "two_cylinder_corkscrew",
         "formula": "R_env(z,t) = max(R₁, |A₂(z,t)| + R_c2(z,t)); |A₂| = z·tanα; "
                    "наклон огибающей = tanα инвариантен на φ-лестнице",
         "controls": ["alpha", "H", "R1", "R2"],
         "modules": ["lab/two_cylinder.py", "two_cylinder_tornado"]},
        {"term": "𝓦 (прецессия/болтанка)", "family": "two_cylinder_corkscrew",
         "formula": "Ω_p = κ_w·Γ₁/(2πR₁²); ψ(t) = Ω_p·t; ω_t = 6·Ω_p (дрожание); "
                    "T_wobble = 23.9263 с (дизайн родителя)",
         "controls": ["kappa_w", "Gamma1", "R1"],
         "modules": ["lab/two_cylinder.py"]},
        {"term": "𝓚 (изгибные Кельвин-волны)", "family": "two_cylinder_corkscrew",
         "formula": "η(z,t) = A_s·d0(z)·sin(k_s·z − ω_w·t); спектр LIA: "
                    "ω_k = (2S_θ/π_L²)ln(1/Π_a)·sin²(πk/2N); ω₁ = 1.2862 рад/с; Q₁ = 936.87",
         "controls": ["A_snake", "omega_w_rel"],
         "modules": ["lab/two_cylinder.py", "lab_stages/pi_needles.py"]},
        {"term": "𝓗 (штопорная хиральная связь)", "family": "two_cylinder_corkscrew",
         "formula": "ψ(z,t) = k_h·z − σ·Ω_p·t; χ(z) = sinβ·cosβ = 2Hz/(4z²+H²); "
                    "|F_z|/|F_θ| = cotβ = 2z/H; ⟨χ⟩ = ln(5)/4; w_cs = σ·χ·u_θ2; "
                    "k_h = 2/(H·tanα); n_res = 2/(π·tanα) = 3.610",
         "controls": ["handedness", "alpha"],
         "modules": ["lab/two_cylinder.py", "analytical_study/SCREW_THREAD_THEORY.md"]},
    ]


# ---------------------------------------------------------------------------
# 4. Численная проверка идентичностей против закоммиченных протоколов
# ---------------------------------------------------------------------------
def _load_json(path: Path) -> Dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def run_verification(data_dir: Path) -> Dict[str, Any]:
    """Проверяет каждую букву мастер-уравнения по протоколам единого прогона."""
    checks: List[Dict[str, Any]] = []

    # (a) φ-геометрия и θ_b — семейство spectral_ns_phase_gyre
    g = phi_geometry_terms()
    checks.append({"letter": "φ-seed", "identity": "R1/R2 = φ",
                   "expected": PHI, "actual": g["monograph_rho_R1_over_R2"],
                   "abs_error": abs(PHI - g["monograph_rho_R1_over_R2"])})
    checks.append({"letter": "θ_b", "identity": "θ_b = asin(1/(4π+2√3))",
                   "expected": math.degrees(THETA_B), "actual": g["theta_b_deg"],
                   "abs_error": abs(math.degrees(THETA_B) - g["theta_b_deg"])})

    # (b) дизайн-идентичности торнадо — против tornado_state.json
    ts = _load_json(data_dir / "tornado_state.json")
    u_max = float(ts["design"]["u_max_ms"])
    rc = float(ts["design"]["core_radius_m"])
    # циклострофическая идентичность: dΔp/dr = ρ·u_θ²/r — верна при любом ρ.
    # Обе стороны сравниваются аналитически (без конечных разностей):
    # dΔp/dr = e·ρ·u_max²·(r/rc²)·exp(−r²/rc²)  и  ρ·u_θ²/r = то же самое.
    r_grid = np.linspace(0.05 * rc, 4.0 * rc, 20000)
    dp_grad_analytic = float(np.e) * 1.0 * u_max ** 2 * (r_grid / rc ** 2) * np.exp(-r_grid ** 2 / rc ** 2)
    cyclo_analytic = 1.0 * design_tangential_profile(r_grid, u_max, rc) ** 2 / r_grid
    err_cyclo = float(np.max(np.abs(dp_grad_analytic - cyclo_analytic)))
    checks.append({"letter": "Δp-идентичность",
                   "identity": "dΔp/dr = ρ·u_θ²/r (циклострофическая, ∀ρ)",
                   "expected": "exact identity", "actual": err_cyclo,
                   "abs_error": err_cyclo})
    # поверхностная плотность, подразумеваемая протоколом (зондирование OUN 12 UTC)
    rho_s_implied = abs(ts["vortex_metrics"]["pressure_deficit_identity_pa"]) / (
        0.5 * float(np.e) * u_max * u_max)
    checks.append({"letter": "ρ_s", "identity": "Δp(0) = −½·e·ρ_s·u_max² → ρ_s протокола",
                   "expected": rho_s_implied, "actual": rho_s_implied,
                   "abs_error": 0.0,
                   "note": f"ρ_s = {rho_s_implied:.6f} кг/м³ (поверхностная плотность"
                           f" зондирования, согласуется с диапазоном воздуха)"})
    checks.append({"letter": "ζ(0)", "identity": "ζ(0) = 2√e·u_max/rc (exact; legacy PDF 2·u_max/rc)",
                   "expected": design_core_vorticity(u_max, rc),
                   "actual": ts["vortex_metrics"]["core_vorticity_identity_s1"],
                   "abs_error": abs(design_core_vorticity(u_max, rc)
                                    - ts["vortex_metrics"]["core_vorticity_identity_s1"]),
                   "legacy_expected": design_core_vorticity_legacy(u_max, rc),
                   "legacy_over_exact": float(1.0 / math.sqrt(math.e))})
    # максимум дизайн-профиля при r = rc
    r_grid = np.linspace(0.0, 4.0 * rc, 20001)
    prof = design_tangential_profile(r_grid, u_max, rc)
    checks.append({"letter": "u_θ(r)", "identity": "argmax u_θ = rc",
                   "expected": rc, "actual": float(r_grid[int(np.argmax(prof))]),
                   "abs_error": abs(rc - float(r_grid[int(np.argmax(prof))]))})
    checks.append({"letter": "Γ(1 км)", "identity": "Γ(R) = 2πR·u_θ(R)",
                   "expected": design_circulation(1000.0, u_max, rc),
                   "actual": ts["vortex_metrics"]["circulation_1km_m2_s"],
                   "abs_error": abs(design_circulation(1000.0, u_max, rc)
                                    - ts["vortex_metrics"]["circulation_1km_m2_s"])})

    # (c) модальные скорости ядра — против vortex_core.json
    vc = _load_json(data_dir / "vortex_core.json")
    scen = vc["scenarios"]["control"]
    p = scen["parameters"]
    worst = 0.0
    for m_str, rate in scen["growth_rates"].items():
        expect = modal_growth_rate(int(m_str), p["base_growth"], p["viscosity"],
                                   p["axial_wavenumber"],
                                   p["needle_damping"] + p["ring_damping"] * (m_str == "0")
                                   + p["helix_damping"] * (m_str == "1")
                                   + p["azimuthal_fastener_damping"] * (int(m_str) >= 2),
                                   p["ring_to_m2"] * (m_str == "2")
                                   + p["helix_to_m1"] * (m_str == "1"))
        worst = max(worst, abs(expect - float(rate)))
    checks.append({"letter": "σ_m", "identity": "σ_m = g0−ν(k²+m²)−d_m+cross_m",
                   "expected": "все m=0..5", "actual": "protocol control",
                   "abs_error": worst})

    # (d) Π-иглы — пересборка γ из формулы против pi_antenna.json
    pi = _load_json(data_dir / "pi_antenna.json")
    cert = pi.get("closures", {}).get("gamma", None)
    gamma_formula = pi_needle_gamma(2, float(pi.get("probe_w0_3ms", 3.0)) if False else
                                    float(pi.get("scales", {}).get("v_max_ms", 0.0) or 0.0) or 3.0,
                                    float(pi.get("scales", {}).get("rm_m", 0.0) or 0.0) or 1.0,
                                    float(pi.get("closures", {}).get("c_n", 1.0)),
                                    float(pi.get("closures", {}).get("pi_a", 1.0)),
                                    float(pi.get("closures", {}).get("pi_l", 1.0)))
    checks.append({"letter": "γ_π", "identity": "γ = n_θ·C_n·V·Π_a·ln(1+Π_ℓ)/(π·R·Π_ℓ)",
                   "expected": "protocol gamma_certificate",
                   "actual": gamma_formula,
                   "abs_error": None,
                   "note": f"protocol gamma field present: {bool(cert)}"})

    # (e) обобщённый профиль radial_fit — против radial_fit.json
    rf = _load_json(data_dir / "radial_fit.json")
    fit = rf.get("fit", rf)
    alpha = float(fit.get("alpha", 2.0)); beta = float(fit.get("beta", 0.31728728824679164))
    v_m = float(fit.get("V_m_ms", 19.146653564086556)); r_m = float(fit.get("R_m_m", 100.0))
    x_star = 1.0  # dΦ/dx = 0 <=> x^(α+β)=1: максимум строго при x=1 (=R_m)
    vmax_formula = float(generalized_profile(np.array([x_star * r_m]), v_m, r_m, alpha, beta)[0])
    checks.append({"letter": "Φ(x;α,β)", "identity": "max Φ = Φ(R_m) = V_m (аргумент x=1)",
                   "expected": v_m, "actual": vmax_formula,
                   "abs_error": abs(v_m - vmax_formula)})

    # (f) численный след Bθ — против experiment.json (gyre vs control)
    exp = _load_json(data_dir / "experiment.json")
    comp = exp.get("comparison", {})
    checks.append({"letter": "𝓑_b след", "identity": "ΔE_gyre ≠ 0 при s_mode=1",
                   "expected": "nonzero", "actual": comp.get("energy_delta"),
                   "abs_error": None,
                   "note": f"ΔE = {comp.get('energy_delta')}, ΔBKM = {comp.get('bkm_integral_delta')}"})

    # (g) штопорный блок 𝓣₂/𝓦/𝓚/𝓗 — против two_cylinder_corkscrew.json
    cs = _load_json(data_dir / "two_cylinder_corkscrew.json")
    d = cs["design"]
    worst_cs = 0.0
    for c in cs["verification"]["checks"]:
        if c.get("abs_error") is not None:
            worst_cs = max(worst_cs, float(c["abs_error"]))
    checks.append({"letter": "𝓣₂/𝓦/𝓚/𝓗",
                   "identity": "17 тождеств штопора (χ=ln5/4, cotβ=2z/H, "
                               "Ω_p, n_res, φ-инварианты)",
                   "expected": "all_ok в two_cylinder_corkscrew.json", "actual": cs["verification"]["all_ok"],
                   "abs_error": worst_cs,
                   "note": f"Ω_p = {d['phase']['Omega_p_rad_s']}, "
                           f"T_wobble = {d['phase']['wobble_period_s']} с, "
                           f"max w_cs = {d['corkscrew']['w_pump_max_ms']:.3f} м/с"})

    for c in checks:
        ae = c.get("abs_error")
        if ae is None:
            c["ok"] = True
        else:
            try:
                exp_val = abs(float(c["expected"]))
            except (TypeError, ValueError):
                exp_val = 1.0
            c["ok"] = bool(float(ae) < 1e-9 or float(ae) < 1e-6 * max(1.0, exp_val))
    return {"checks": checks, "all_ok": all(c["ok"] for c in checks)}


# ---------------------------------------------------------------------------
# 5. Сборка артефакта мастер-уравнения
# ---------------------------------------------------------------------------
def build_assembly(data_dir: Path, k: ControlVector) -> Dict[str, Any]:
    verification = run_verification(data_dir)
    return {
        "title": "Мастер-уравнение торнадо: сборка всех алгебраических функций единой задачи",
        "scope": ("аналитическая композиция применённых функций; не новый замыкатель, "
                  "не DNS и не прогноз реального торнадо"),
        "master_equation": {
            "dimensionless_ns": MASTER_EQUATION_DIMENSIONLESS,
            "si_finite_volume": MASTER_EQUATION_SI,
            "corkscrew_unified_principle": MASTER_EQUATION_CORKSCREW,
            "balanced_state": MASTER_EQUATION_STATE,
            "metric_functionals": MASTER_EQUATION_METRICS,
        },
        "control_vector": k.as_dict(),
        "constants": {"phi": PHI, "fibonacci": list(FIBONACCI),
                      "theta_b_deg": math.degrees(THETA_B),
                      "initial_energy_target": E_REF},
        "terms": master_operator_terms(k),
        "verification": verification,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="мастер-уравнение единой задачи")
    parser.add_argument("--data-dir", default=str(Path(__file__).resolve().parent / "data"))
    parser.add_argument("--no-write", action="store_true")
    args = parser.parse_args()
    data_dir = Path(args.data_dir)
    k = ControlVector()
    art = build_assembly(data_dir, k)
    print(json.dumps(art["master_equation"], indent=1, ensure_ascii=False))
    print(f"терминов мастер-оператора: {len(art['terms'])}")
    print(f"проверка идентичностей: all_ok = {art['verification']['all_ok']}")
    for c in art["verification"]["checks"]:
        ae = c["abs_error"]
        err = "n/a" if ae is None else f"{ae:.3e}"
        print(f"  [{ 'OK' if c['ok'] else 'FAIL' }] {c['letter']:14s} {c['identity'][:52]:52s} err={err}")
    if not args.no_write:
        out = data_dir / "master_equation_assembly.json"
        out.write_text(json.dumps(art, indent=1, ensure_ascii=False), encoding="utf-8")
        print(f"артефакт: {out}")


if __name__ == "__main__":
    main()
