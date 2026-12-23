#!/usr/bin/env python3
"""
Аналитический анализ чувствительности и разложение по параметру поправки
b = 1 / (4*pi + 2*sqrt(3)) (из сопутствующего репозитория
https://github.com/wild8highlander/navier-stokes-b) для узлов tornado-lab:
  - Узел 1: sin(beta) -> sin(beta) * (1 - b)
  - Узел 2: sin(beta) -> sin(beta) - b
  - Узел 3: gamma     -> gamma * (1 +/- b)

Запуск: python3 research/b_correction_analysis.py
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

B_CONST = 1.0 / (4.0 * math.pi + 2.0 * math.sqrt(3.0))
PI_A = math.pi / 1200.0
PI_L = math.pi / 30.0
DURATION_S = 2340.0
COUPLET_SEPARATION_M = 107.3723262340948
AZIMUTHAL_SHEAR_S1 = 0.43307248367349316
R0 = COUPLET_SEPARATION_M / 2.0
V0 = AZIMUTHAL_SHEAR_S1 * R0
RM_RATIO = 1.0 + PI_L / 2.0
STARTS = 3
GAMMA0 = (4.0 * V0 * PI_A * math.log(1.0 + PI_L)) / (math.pi * R0 * PI_L)

plt.rcParams.update({
    "figure.dpi": 160,
    "savefig.bbox": "tight",
    "font.size": 9.8,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.grid": True,
    "grid.alpha": 0.25,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def screw_metrics(sin_b: float) -> dict:
    sin_b = max(1e-9, min(1.0, sin_b))
    cos2 = max(0.0, 1.0 - sin_b * sin_b)
    cos_b = math.sqrt(cos2)
    beta = math.asin(sin_b)
    chi = sin_b * cos_b
    gxx = 1.0 - 0.5 * cos2
    eta_z = cos2
    n_turns = 0.0 if sin_b >= 1.0 else (cos_b / sin_b) / (2.0 * RM_RATIO)
    n_res = 2.0 * STARTS * n_turns
    return {
        "sin_beta": sin_b,
        "beta_deg": math.degrees(beta),
        "chi": chi,
        "chi_over_max": chi / 0.5,
        "gamma_xx": gxx,
        "eta_heave": eta_z,
        "trace_invariant": 2.0 * gxx + eta_z,
        "n_turns": n_turns,
        "n_res_kelvin": n_res,
        "cot_beta": cos_b / sin_b,
    }


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    data_dir = root / "data"
    plots_dir = root / "plots"
    data_dir.mkdir(parents=True, exist_ok=True)
    plots_dir.mkdir(parents=True, exist_ok=True)

    # 1. Точные значения для трёх узлов при n_theta = 4 (sin_beta_0 = 0.75)
    sb0 = 0.75
    cases = {
        "baseline": screw_metrics(sb0),
        "mult_1_minus_b": screw_metrics(sb0 * (1.0 - B_CONST)),
        "mult_1_plus_b": screw_metrics(sb0 * (1.0 + B_CONST)),
        "add_minus_b": screw_metrics(sb0 - B_CONST),
        "add_plus_b": screw_metrics(sb0 + B_CONST),
    }

    # Проверка попадания в beta = 45° (sin_beta = 1/sqrt(2))
    sb_45 = 1.0 / math.sqrt(2.0)
    b_exact_mult = 1.0 - sb_45 / sb0
    b_exact_add = sb0 - sb_45

    # Проверка попадания в n_res = 3 (точная мода Кельвина k = 3)
    # 2 * s * cot(beta) / (2 * RM_RATIO) = 3 => cot(beta) = RM_RATIO
    sin_b_res3 = 1.0 / math.sqrt(1.0 + RM_RATIO * RM_RATIO)
    b_exact_res3_add = sb0 - sin_b_res3

    # 2. Затухание gamma * (1 +/- b)
    def damp_case(mult: float) -> dict:
        g = GAMMA0 * mult
        ef = g * DURATION_S
        surv = math.exp(-ef)
        z = (3.0 / g) * (1.0 - surv)
        return {"mult": mult, "gamma_s1": g, "e_folds": ef, "survival": surv, "final_z_m": z}

    damping = {
        "baseline": damp_case(1.0),
        "gamma_1_plus_b": damp_case(1.0 + B_CONST),
        "gamma_1_minus_b": damp_case(1.0 - B_CONST),
    }

    # 3. Точные коэффициенты разложения Тейлора по d(sin_beta) = eps около sin_b0 = 3/4
    c0 = math.sqrt(1.0 - sb0 * sb0)
    taylor = {
        "dchi_dsinb": c0 - (sb0 * sb0) / c0,
        "dGxx_dsinb": sb0,
        "deta_heave_dsinb": -2.0 * sb0,
        "d_nres_dsinb": -(STARTS / RM_RATIO) / (sb0 * sb0 * c0),
        "dz_dgamma_rel_at_T": -1.0 + (DURATION_S * GAMMA0 * math.exp(-GAMMA0 * DURATION_S)) / (1.0 - math.exp(-GAMMA0 * DURATION_S)),
    }

    # 4. График чувствительности к параметру b in [0, 0.12]
    b_grid = np.linspace(0.0, 0.12, 241)
    chi_mult = [screw_metrics(sb0 * (1.0 - x))["chi"] for x in b_grid]
    chi_add = [screw_metrics(sb0 - x)["chi"] for x in b_grid]
    nres_mult = [screw_metrics(sb0 * (1.0 - x))["n_res_kelvin"] for x in b_grid]
    nres_add = [screw_metrics(sb0 - x)["n_res_kelvin"] for x in b_grid]
    z_plus = [damp_case(1.0 + x)["final_z_m"] for x in b_grid]
    z_minus = [damp_case(1.0 - x)["final_z_m"] for x in b_grid]

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.2, 4.1))

    ax1.plot(b_grid, chi_mult, color="#2f7d73", lw=2.2, label=r"$\sin\beta\cdot(1-b)$")
    ax1.plot(b_grid, chi_add, color="#c98a4b", lw=2.0, ls="--", label=r"$\sin\beta - b$")
    ax1.axvline(B_CONST, color="#b23a48", ls=":", lw=1.6, label=rf"$b = {B_CONST:.4f}$")
    ax1.axhline(0.5, color="#6f7782", ls="--", lw=1.0, label=r"$\chi_{\max} = 0{,}5$")
    ax1.set_xlabel("Параметр поправки b")
    ax1.set_ylabel("Хиральность χ")
    ax1.set_title("1. Выход на максимум кручения")
    ax1.legend(fontsize=7.8)

    ax2.plot(b_grid, nres_mult, color="#2f7d73", lw=2.2, label=r"$\sin\beta\cdot(1-b)$")
    ax2.plot(b_grid, nres_add, color="#c98a4b", lw=2.0, ls="--", label=r"$\sin\beta - b$")
    ax2.axvline(B_CONST, color="#b23a48", ls=":", lw=1.6, label=rf"$b = {B_CONST:.4f}$")
    ax2.axhline(3.0, color="#2e4a62", ls="--", lw=1.1, label="Мода Кельвина k = 3")
    ax2.set_xlabel("Параметр поправки b")
    ax2.set_ylabel(r"Резонансная мода $n_{\mathrm{res}}$")
    ax2.set_title("2. Сдвиг к синхронизму k = 3")
    ax2.legend(fontsize=7.8)

    ax3.plot(b_grid, z_plus, color="#2e4a62", lw=2.2, label=r"$\gamma\cdot(1+b)$")
    ax3.plot(b_grid, z_minus, color="#b23a48", lw=2.0, ls="--", label=r"$\gamma\cdot(1-b)$")
    ax3.axvline(B_CONST, color="#b23a48", ls=":", lw=1.6, label=rf"$b = {B_CONST:.4f}$")
    ax3.set_xlabel("Параметр поправки b")
    ax3.set_ylabel("Итоговый уход z(T), м")
    ax3.set_title("3. Чувствительность сноса к b")
    ax3.legend(fontsize=7.8)

    fig.suptitle(r"Чувствительность резьбы и затухания к поправке $b = 1/(4\pi + 2\sqrt{3})$", y=1.03, fontsize=12.5, fontweight="bold")
    fig.savefig(plots_dir / "07_b_correction_sensitivity.png")
    plt.close(fig)

    out = {
        "b_const": B_CONST,
        "one_over_b": 1.0 / B_CONST,
        "exact_targets": {
            "b_for_beta_45_mult": b_exact_mult,
            "b_for_beta_45_add": b_exact_add,
            "b_for_nres_3_add": b_exact_res3_add,
            "rel_diff_b_vs_45_mult": abs(B_CONST - b_exact_mult) / b_exact_mult,
            "rel_diff_b_vs_res3_add": abs(B_CONST - b_exact_res3_add) / b_exact_res3_add,
        },
        "screw_cases": cases,
        "damping_cases": damping,
        "taylor_sensitivities": taylor,
    }
    (data_dir / "b_correction_results.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print("Saved data/b_correction_results.json and plots/07_b_correction_sensitivity.png")
    print(f"b = {B_CONST:.10f}")
    print(f"  b for exact beta=45° (mult): {b_exact_mult:.10f} (rel diff {abs(B_CONST-b_exact_mult)/b_exact_mult*100:.2f}%)")
    print(f"  b for exact beta=45° (add) : {b_exact_add:.10f}")
    print(f"  b for exact n_res=3  (add) : {b_exact_res3_add:.10f} (rel diff {abs(B_CONST-b_exact_res3_add)/b_exact_res3_add*100:.2f}%)")


if __name__ == "__main__":
    main()
