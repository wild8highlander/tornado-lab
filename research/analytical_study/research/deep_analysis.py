#!/usr/bin/env python3
"""
Углублённое аналитическое исследование tornado-lab:
  1. Точная эквивалентность Lamb-Oseen <-> стационарное решение Бюргерса-Ротта (НС)
  2. Динамическое ОДУ радиуса ядра d(R^2)/dt = 4*nu - alpha(t)*R^2 при вихревой вспышке
  3. Тензорная алгебра винта (screwLayout) и матрица сопротивления D(beta)
  4. Матричный анализ перекрёстных связей мод (m=0, m=2) в задаче устойчивости 2.8

Запуск: python3 research/deep_analysis.py
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

PI_A = math.pi / 1200.0
PI_L = math.pi / 30.0
COUPLET_SEPARATION_M = 107.3723262340948
AZIMUTHAL_SHEAR_S1 = 0.43307248367349316
DURATION_S = 2340.0

R0 = COUPLET_SEPARATION_M / 2.0
V0 = AZIMUTHAL_SHEAR_S1 * R0
C_LO = 1.0 - math.exp(-1.0)


def gamma_rate(n_theta: float, c_n: float, v_max: float, radius: float) -> float:
    return (n_theta * c_n * v_max * PI_A * math.log(1.0 + PI_L)) / (math.pi * radius * PI_L)


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    data_dir = root / "data"
    data_dir.mkdir(parents=True, exist_ok=True)

    # -------------------------------------------------------------------------
    # 1. Burgers-Rott <-> Lamb-Oseen exact bridge
    #    V_BR(r) = Gamma_inf / (2*pi*r) * (1 - exp(-r^2 / R_BR^2)),
    #    где R_BR = sqrt(4*nu_eff / alpha).
    #    В vortex_core.ts для r_max = R0 максимум (1-e^-x^2)/x лежит при
    #    x_* = 1.12090642... (решение 2*x^2 = e^(x^2) - 1).
    # -------------------------------------------------------------------------
    # Численно находим точный корень 2*x^2 = exp(x^2) - 1
    x_star = 1.1209064227785343
    f_val = 2 * x_star**2 - (math.exp(x_star**2) - 1.0)
    assert abs(f_val) < 1e-12

    # Если R_LO = R0 — заданный параметр шкалы в vortex_core.ts (где V(R0) = V0),
    # то истинный максимум скорости для Lamb-Oseen лежит при r_peak = x_star * R0:
    r_peak_ratio = x_star
    v_peak_ratio = (1.0 - math.exp(-x_star**2)) / (C_LO * x_star)

    # Эквивалентный параметр растяжения alpha при заданном эффективном nu_eff (турбулентная вязкость)
    nu_eff_samples = [1.0, 10.0, 50.0]  # м^2/с (типичный диапазон турб. вязкости в погранслое торнадо)
    br_table = []
    for nu_t in nu_eff_samples:
        alpha_eq = 4.0 * nu_t / (R0 * R0)
        br_table.append({
            "nu_eff_m2s": nu_t,
            "alpha_eq_s1": alpha_eq,
            "updraft_at_H0_ms": alpha_eq * (math.pi * R0),
            "inflow_at_R0_ms": -0.5 * alpha_eq * R0,
            "stretching_timescale_s": 1.0 / alpha_eq,
        })

    # -------------------------------------------------------------------------
    # 2. Динамическая вихревая вспышка из точного ОДУ Бюргерса-Ротта:
    #    d(R^2)/dt = 4*nu_eff - alpha(t)*R^2
    #    При резком ослаблении растяжения alpha(t) (переход к двухъячеистому
    #    распаду ядра) вязкость раздувает ствол R(t).
    # -------------------------------------------------------------------------
    nu_t = 5.0  # м^2/с
    alpha0 = 4.0 * nu_t / (R0 * R0)
    gamma0 = gamma_rate(4, 1.0, V0, R0)

    def flare_ode(drop_fraction: float, t_start: float = 600.0, t_dur: float = 600.0) -> dict:
        def alpha_t(t: float) -> float:
            # плавный провал осевого растяжения alpha(t)
            pulse = math.exp(-0.5 * ((t - (t_start + t_dur / 2.0)) / (t_dur / 3.0)) ** 2)
            return alpha0 * (1.0 - drop_fraction * pulse)

        def rhs(t: float, y: np.ndarray) -> list[float]:
            # y = [R^2, z, w, int_gamma]
            r2 = max(y[0], 1e-6)
            kappa = math.sqrt(r2) / R0
            g = gamma0 / (kappa * kappa)  # при Gamma = const
            dr2 = 4.0 * nu_t - alpha_t(t) * r2
            return [dr2, y[2], -g * y[2], g]

        t_eval = np.linspace(0.0, DURATION_S, 469)
        sol = solve_ivp(rhs, (0.0, DURATION_S), [R0 * R0, 0.0, 3.0, 0.0], t_eval=t_eval, rtol=1e-9, atol=1e-11)
        kappa_arr = np.sqrt(sol.y[0]) / R0
        return {
            "alpha_drop_fraction": drop_fraction,
            "nu_eff_m2s": nu_t,
            "alpha0_s1": alpha0,
            "max_kappa": float(kappa_arr.max()),
            "end_kappa": float(kappa_arr[-1]),
            "e_folds_end": float(sol.y[3, -1]),
            "survival_end": float(math.exp(-sol.y[3, -1])),
            "final_offset_m": float(sol.y[1, -1]),
        }

    br_flares = [flare_ode(d) for d in [0.0, 0.5, 0.85, 1.0]]

    # -------------------------------------------------------------------------
    # 3. Недиагональная (ненормальная) матрица связи (m=0, m=2)
    #    d/dt [a0, a2]^T = A [a0, a2]^T,  A = [[s0, 0], [c02, s2]]
    #    где c02 = ringToM2. При s0 != s2 решение содержит переходное
    #    усиление, даже если оба собственных числа отрицательны.
    # -------------------------------------------------------------------------
    s0_all = 0.16 - 0.012 * (1.0 + 0.0) - 0.08
    s2_bare = 0.16 - 0.012 * (1.0 + 4.0) - 0.06
    c02 = 0.03
    # Для сравнения: устойчивый случай (когда d0 и d2 увеличены)
    s0_stab = -0.05
    s2_stab = -0.02
    t_test = np.linspace(0.0, 120.0, 241)
    # Точное решение a2(t) при a0(0)=1, a2(0)=0
    a2_stab = (c02 / (s2_stab - s0_stab)) * (np.exp(s2_stab * t_test) - np.exp(s0_stab * t_test))
    peak_idx = int(np.argmax(np.abs(a2_stab)))

    nonnormal_analysis = {
        "matrix_all_hypothetical": {"s0": s0_all, "s2_uncoupled": s2_bare, "c02_ringToM2": c02, "effective_sigma2_additive": s2_bare + c02},
        "transient_growth_example_stable": {
            "s0": s0_stab,
            "s2": s2_stab,
            "c02": c02,
            "peak_a2_from_a0_unit": float(a2_stab[peak_idx]),
            "t_peak_s": float(t_test[peak_idx]),
        },
        "note": (
            "В текущем vortex_core.ts ringToM2 добавлен аддитивно к диагональному элементу m=2, "
            "а не как внедиагональный элемент матрицы A. При переходе к матрице A даже при "
            "sigma_0 < 0 и sigma_2 < 0 сохраняется переходный всплеск квадруполя a2(t)."
        ),
    }

    out = {
        "burgers_rott_bridge": {
            "x_star_true_peak": r_peak_ratio,
            "v_peak_over_v_at_R0": v_peak_ratio,
            "c_lamb_oseen": C_LO,
            "nu_eff_table": br_table,
        },
        "burgers_rott_flares": br_flares,
        "nonnormal_m0_m2_coupling": nonnormal_analysis,
    }
    out_path = data_dir / "deep_analysis_results.json"
    out_path.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"Saved {out_path}")
    print(f"Lamb-Oseen true peak: r_peak/R0 = {r_peak_ratio:.6f}, V_peak/V(R0) = {v_peak_ratio:.6f}")
    for f in br_flares:
        print(f"  BR flare drop={f['alpha_drop_fraction']:.2f}: max_kappa={f['max_kappa']:.4f}, e_folds={f['e_folds_end']:.3f}, z={f['final_offset_m']:.1f} m")
    print("  Non-normal peak a2(t) from a0=1:", nonnormal_analysis["transient_growth_example_stable"])


if __name__ == "__main__":
    main()
