#!/usr/bin/env python3
"""
Полное численно-аналитическое исследование моделей tornado-lab (Stage 2: 2.7 + 2.8)
с отдельным анализом винтов (screwLayout), заклёпок/азимутального крепежа (m >= 2)
и вихревых вспышек (vortex breakdown / утолщение ствола ядра R_c(t)).

Запуск: python3 research/full_analysis.py
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

# =============================================================================
# Константы из app/src/physics/needles.ts (Stage-2 section 2.7)
# =============================================================================
PI_A = math.pi / 1200.0
PI_L = math.pi / 30.0
ASPECT = PI_L / PI_A  # 40.0
COLLAR = 1200
N_STATIONS = 30
PHI = (1.0 + math.sqrt(5.0)) / 2.0
GOLDEN_COLLAR_STEP = round(COLLAR / (PHI * PHI))  # 458

COUPLET_SEPARATION_M = 107.3723262340948
AZIMUTHAL_SHEAR_S1 = 0.43307248367349316  # S_theta = V_max / R_c
DURATION_S = 2340.0
STORM_SPEED_MS = 9.52539076923077
TRACK_BEARING_DEG = 72.97363511176708
SUBGRID_YARDSTICK_M = 250.0
RHO_REF = 1.15
CERTIFIED_GAMMA = 0.0013728838912813

R0 = COUPLET_SEPARATION_M / 2.0
V0 = AZIMUTHAL_SHEAR_S1 * R0
GAMMA_CIRC_0 = 2.0 * math.pi * R0 * V0  # сохраняемая циркуляция ядра
H0 = math.pi * R0
L0 = PI_L * R0
A0 = PI_A * R0


def gamma_rate(n_theta: float, c_n: float, v_max: float = V0, radius: float = R0) -> float:
    return (n_theta * c_n * v_max * PI_A * math.log(1.0 + PI_L)) / (math.pi * radius * PI_L)


def lia_beta_matrix(v_max: float = V0, radius: float = R0) -> float:
    beta_dim = 0.5 * radius * v_max * math.log(1.0 / PI_A)
    dz = PI_L * radius
    return beta_dim / (dz * dz)


def kelvin_omega(k: int, beta_mat: float) -> float:
    mu = -4.0 * math.sin((math.pi * k) / (2.0 * N_STATIONS)) ** 2
    return beta_mat * abs(mu)


def screw_layout(n_theta: float, starts: int = 3) -> dict:
    sin_b = min(1.0, starts / max(n_theta, 1e-9))
    cos2 = max(0.0, 1.0 - sin_b * sin_b)
    cos_b = math.sqrt(cos2)
    rm = 1.0 + PI_L / 2.0
    n_turns = 0.0 if sin_b >= 1.0 else cos_b / sin_b / (2.0 * rm)
    pitch_m = float("inf") if n_turns <= 0 else H0 / n_turns
    return {
        "n_theta": n_theta,
        "starts": starts,
        "sin_beta": sin_b,
        "cos_beta": cos_b,
        "beta_deg": math.degrees(math.asin(sin_b)),
        "eta_lat": 2.0 - cos2,
        "eta_heave": cos2,
        "trace_sum": (2.0 - cos2) + cos2,
        "chi": sin_b * cos_b,
        "chi_fraction_of_max": (sin_b * cos_b) / 0.5,
        "gamma_xx_lateral": 1.0 - 0.5 * cos2,
        "n_turns": n_turns,
        "pitch_m": None if math.isinf(pitch_m) else pitch_m,
        "pitch_over_D": None if math.isinf(pitch_m) else pitch_m / (2.0 * R0),
        "scruton_pitch_m": 10.0 * R0,
    }


def harmonic_moments(n_theta: int, step: int, max_m: int = 12) -> dict:
    """Нормированные азимутальные мультиполи |M_m| / (N * n_theta) по всем 30 ярусам."""
    out = {}
    for m in range(1, max_m + 1):
        re = 0.0
        im = 0.0
        for s in range(N_STATIONS):
            for arm in range(n_theta):
                theta = s * (2.0 * math.pi * step / COLLAR) + (2.0 * math.pi * arm / n_theta)
                re += math.cos(m * theta)
                im += math.sin(m * theta)
        out[str(m)] = math.hypot(re, im) / (N_STATIONS * n_theta)
    return out


def modal_growth_rates(modes: list[int], params: dict) -> dict[int, float]:
    out = {}
    for m in modes:
        damping = 0.0
        if m == 1:
            damping += params.get("needleDamping", 0.0) + params.get("helixDamping", 0.0)
        if m == 0:
            damping += params.get("ringDamping", 0.0)
        if m >= 2:
            damping += params.get("azimuthalFastenerDamping", 0.0)
        cross = 0.0
        if m == 2:
            cross += params.get("ringToM2", 0.0)
        if m == 1:
            cross += params.get("helixToM1", 0.0)
        sigma = (
            params["baseGrowth"]
            - params["viscosity"] * (params["axialWavenumber"] ** 2 + m * m)
            - damping
            + cross
        )
        out[m] = sigma
    return out


def simulate_vortex_flare(
    kappa_peak: float,
    t_center: float = 900.0,
    width_s: float = 240.0,
    w0: float = 3.0,
    n_theta: int = 4,
    c_n: float = 1.0,
    mode: str = "circulation_conserved",
) -> dict:
    """
    Численное моделирование «вихревой вспышки» (vortex breakdown / core swelling).
    Радиус ядра: R(t) = R0 * (1 + (kappa_peak - 1) * exp(-0.5 * ((t - t_center)/width_s)^2)).
    Режимы:
      - 'circulation_conserved': Gamma = 2*pi*R*V = const => S_theta(t) = S0 / kappa(t)^2
      - 'vmax_conserved':        V_max = const => S_theta(t) = S0 / kappa(t)
    ОДУ для бокового сноса ствола: dz/dt = w, dw/dt = -gamma(t) * w.
    """
    gamma0 = gamma_rate(n_theta, c_n, V0, R0)
    beta0 = lia_beta_matrix(V0, R0)
    omega1_0 = kelvin_omega(1, beta0)

    def kappa(t: float) -> float:
        return 1.0 + (kappa_peak - 1.0) * math.exp(-0.5 * ((t - t_center) / width_s) ** 2)

    def gamma_t(t: float) -> float:
        k = kappa(t)
        if mode == "circulation_conserved":
            return gamma0 / (k * k)
        return gamma0 / k

    def rhs(t: float, y: np.ndarray) -> list[float]:
        # y = [z, w, int_gamma]
        g = gamma_t(t)
        return [y[1], -g * y[1], g]

    t_eval = np.linspace(0.0, DURATION_S, 469)
    sol = solve_ivp(rhs, (0.0, DURATION_S), [0.0, w0, 0.0], t_eval=t_eval, rtol=1e-9, atol=1e-11)
    k_arr = np.array([kappa(t) for t in t_eval])
    g_arr = np.array([gamma_t(t) for t in t_eval])
    om1_arr = omega1_0 * (g_arr / gamma0)

    return {
        "kappa_peak": kappa_peak,
        "t_center_s": t_center,
        "width_s": width_s,
        "mode": mode,
        "e_folds_end": float(sol.y[2, -1]),
        "survival_end": float(math.exp(-sol.y[2, -1])),
        "final_offset_m": float(sol.y[0, -1]),
        "final_speed_ms": float(sol.y[1, -1]),
        "min_gamma_s1": float(g_arr.min()),
        "min_omega1_rads": float(om1_arr.min()),
        "q_factor_invariant": float(om1_arr[0] / g_arr[0]),
        "q_factor_at_peak": float(om1_arr.min() / g_arr.min()),
        "max_kappa": float(k_arr.max()),
        "t": t_eval.tolist(),
        "kappa": k_arr.tolist(),
        "gamma": g_arr.tolist(),
        "omega1": om1_arr.tolist(),
        "z_m": sol.y[0].tolist(),
        "w_ms": sol.y[1].tolist(),
    }


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    data_dir = root / "data"
    data_dir.mkdir(parents=True, exist_ok=True)

    # 1. Базовые и масштабные инварианты
    g4 = gamma_rate(4, 1.0)
    beta_mat = lia_beta_matrix()
    om1 = kelvin_omega(1, beta_mat)
    vol_needles_4 = 4 * N_STATIONS * math.pi * A0 * A0 * L0
    vol_core = math.pi * R0 * R0 * H0
    total_phase = AZIMUTHAL_SHEAR_S1 * DURATION_S

    scale_invariance = {
        "R0_m": R0,
        "V0_ms": V0,
        "H0_m": H0,
        "L0_m": L0,
        "a0_m": A0,
        "gamma_certified_s1": g4,
        "gamma_delta_vs_cert": abs(g4 - CERTIFIED_GAMMA),
        "tau_s": 1.0 / g4,
        "tau_min": 1.0 / g4 / 60.0,
        "gamma_over_shear": g4 / AZIMUTHAL_SHEAR_S1,
        "gamma_over_rankine_zeta0": g4 / (2.0 * AZIMUTHAL_SHEAR_S1),
        "analytic_gamma_over_shear": (4 * 1.0 / (math.pi * ASPECT)) * math.log(1.0 + PI_L),
        "total_rotation_phase_rad": total_phase,
        "total_core_turns": total_phase / (2.0 * math.pi),
        "e_folds_T": g4 * DURATION_S,
        "survival_T": math.exp(-g4 * DURATION_S),
        "volume_fraction_n4": vol_needles_4 / vol_core,
        "beta_mat_s1": beta_mat,
        "omega1_rads": om1,
        "omega1_over_shear": om1 / AZIMUTHAL_SHEAR_S1,
        "omega1_continuum_limit_over_shear": 0.5 * math.log(1.0 / PI_A),
        "q1_quality_factor": om1 / g4,
        "gamma_over_omega1": g4 / om1,
        "goldstone_asymptotic_offset_w3_m": 3.0 / g4,
        "live_offset_T_w3_m": (3.0 / g4) * (1.0 - math.exp(-g4 * DURATION_S)),
        "ghost_offset_T_w3_m": 3.0 * DURATION_S,
        "kelvin_band": [{"k": k, "omega_rads": kelvin_omega(k, beta_mat)} for k in range(15)],
    }

    # 2. Симметрия C_n и золотой шаг
    harmonics = {
        "n4_golden_458": harmonic_moments(4, GOLDEN_COLLAR_STEP, 12),
        "n4_aligned_0": harmonic_moments(4, 0, 12),
        "n4_quarter_300": harmonic_moments(4, 300, 12),
        "n3_golden_458": harmonic_moments(3, GOLDEN_COLLAR_STEP, 12),
        "n5_golden_458": harmonic_moments(5, GOLDEN_COLLAR_STEP, 12),
        "n8_golden_458": harmonic_moments(8, GOLDEN_COLLAR_STEP, 12),
        "gcd_golden_collar": math.gcd(GOLDEN_COLLAR_STEP, COLLAR),
        "exact_golden_step": COLLAR / (PHI * PHI),
    }

    # 3. Винты (3-заходная спираль)
    screw_points = [screw_layout(n) for n in [3, 4, 5, 6, 8, 12, 24, 1200]]
    # Оптимальный n_theta для максимума chi (sin beta = 1/sqrt(2) => n_theta = 3*sqrt(2) ~ 4.2426)
    optimal_n_chi = 3.0 * math.sqrt(2.0)

    # 4. Заклёпки / азимутальный крепёж и пороги устойчивости сценариев 2.8
    modes = [0, 1, 2, 3, 4, 5]
    scenarios_spec = {
        "control": {"axialWavenumber": 1.0, "baseGrowth": 0.16, "viscosity": 0.012},
        "needles_only": {"axialWavenumber": 1.0, "baseGrowth": 0.16, "viscosity": 0.012, "needleDamping": 0.12},
        "needles_rings": {
            "axialWavenumber": 1.0, "baseGrowth": 0.16, "viscosity": 0.012,
            "needleDamping": 0.12, "ringDamping": 0.08, "ringToM2": 0.03,
        },
        "needles_rings_helix": {
            "axialWavenumber": 1.0, "baseGrowth": 0.16, "viscosity": 0.012,
            "needleDamping": 0.12, "ringDamping": 0.08, "helixDamping": 0.05,
            "ringToM2": 0.03, "helixToM1": 0.02,
        },
        "all_hypothetical_structures": {
            "axialWavenumber": 1.0, "baseGrowth": 0.16, "viscosity": 0.012,
            "needleDamping": 0.12, "ringDamping": 0.08, "helixDamping": 0.05,
            "azimuthalFastenerDamping": 0.06, "ringToM2": 0.03, "helixToM1": 0.02,
        },
    }
    scenarios_out = {}
    for name, spec in scenarios_spec.items():
        rates = modal_growth_rates(modes, spec)
        max_m = max(rates, key=lambda m: rates[m])
        # Порог ringToM2 при котором sigma_2 = 0:
        d2 = spec.get("azimuthalFastenerDamping", 0.0)
        ring_to_m2_crit = spec["viscosity"] * (spec["axialWavenumber"] ** 2 + 4.0) + d2 - spec["baseGrowth"]
        # Порог azimuthalFastenerDamping для стабилизации m=2:
        d2_crit = max(0.0, spec["baseGrowth"] - spec["viscosity"] * (spec["axialWavenumber"] ** 2 + 4.0) + spec.get("ringToM2", 0.0))
        scenarios_out[name] = {
            "params": spec,
            "growth_rates": {str(m): rates[m] for m in modes},
            "max_growth_rate": rates[max_m],
            "dominant_mode": max_m,
            "ringToM2_critical": ring_to_m2_crit,
            "d2_fastener_critical": d2_crit,
        }

    # 5. Сравнение профилей Рэнкина и Лэмба-Озеена
    c_lo = 1.0 - math.exp(-1.0)
    profiles = {
        "lamb_oseen_c": c_lo,
        "circulation_ratio_inf_LO_to_R": 1.0 / c_lo,
        "zeta0_ratio_LO_to_R": 1.0 / c_lo,
        "phi0_ratio_LO_to_R": 1.0 / (c_lo * c_lo),
        "rankine_phi0_dim": 4.0 * AZIMUTHAL_SHEAR_S1 ** 2,
        "lamb_oseen_phi0_dim": (4.0 / (c_lo * c_lo)) * AZIMUTHAL_SHEAR_S1 ** 2,
        "lamb_oseen_phi_at_R_dim": 2.0 * AZIMUTHAL_SHEAR_S1 * (2.0 * AZIMUTHAL_SHEAR_S1 / c_lo) * math.exp(-1.0),
        "core_circulation_match_at_R": True,
    }

    # 6. Вихревые вспышки (vortex breakdown / core swelling)
    flare_cases = {
        "baseline_kappa_1.0": simulate_vortex_flare(1.0, mode="circulation_conserved"),
        "moderate_kappa_1.5_gamma_const": simulate_vortex_flare(1.5, mode="circulation_conserved"),
        "strong_kappa_2.0_gamma_const": simulate_vortex_flare(2.0, mode="circulation_conserved"),
        "extreme_kappa_3.0_gamma_const": simulate_vortex_flare(3.0, mode="circulation_conserved"),
        "strong_kappa_2.0_vmax_const": simulate_vortex_flare(2.0, mode="vmax_conserved"),
    }
    # Критическое статическое утолщение kappa_crit для gamma*T = 1
    kappa_crit_static_gamma = math.sqrt(g4 * DURATION_S)  # при Gamma = const: gamma0*T / kappa^2 = 1
    kappa_crit_static_vmax = g4 * DURATION_S              # при Vmax = const:  gamma0*T / kappa = 1

    # Также посчитаем чувствительность к C_n и числу иголок для сохранения эффективности при вспышке
    # Чтобы сохранить gamma*T >= 3.213 при постоянном утолщении kappa: n_theta * C_n >= 4 * kappa^2
    flare_summary = {
        "kappa_crit_static_circ_const_eFold1": kappa_crit_static_gamma,
        "kappa_crit_static_vmax_const_eFold1": kappa_crit_static_vmax,
        "compensation_law_circ_const": "n_theta * C_n ~ kappa^2",
        "cases_compact": {
            k: {
                key: val
                for key, val in v.items()
                if key not in ("t", "kappa", "gamma", "omega1", "z_m", "w_ms")
            }
            for k, v in flare_cases.items()
        },
        "cases_timeseries": flare_cases,
    }

    results = {
        "scale_invariance": scale_invariance,
        "harmonics": harmonics,
        "screw": {
            "optimal_n_theta_for_max_chi": optimal_n_chi,
            "points": screw_points,
        },
        "scenarios": scenarios_out,
        "profiles": profiles,
        "vortex_flares": flare_summary,
    }

    out_path = data_dir / "analytical_study_results.json"
    out_path.write_text(json.dumps(results, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"Saved {out_path}")
    print(f"gamma(4,1) = {g4:.16f}, cert diff = {abs(g4 - CERTIFIED_GAMMA):.3e}")
    print(f"Q1 = {om1/g4:.2f}, total turns = {total_phase/(2*math.pi):.2f}")
    print(f"kappa_crit (circ const, gamma*T=1) = {kappa_crit_static_gamma:.3f}")
    for name, c in flare_summary["cases_compact"].items():
        print(
            f"  {name:34s}: e_folds={c['e_folds_end']:.3f}, "
            f"survival={c['survival_end']*100:.2f}%, final_z={c['final_offset_m']:.1f} m"
        )


if __name__ == "__main__":
    main()
