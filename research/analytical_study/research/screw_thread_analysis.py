#!/usr/bin/env python3
"""
Продвинутое аналитическое и численное исследование резьбы винта (screwLayout)
для репозитория tornado-lab:
  - Точная дифференциальная геометрия Френе-Серре (кривизна kappa, кручение tau_h = chi/r_m)
  - Доказательство сохранения полной длины/массы стали: L_tot = s*H/sin(beta) = N*n_theta*pi_L*R_c
  - 3D-проектор нормального сопротивления P_perp(beta) в базисе (e_r, e_theta, e_z)
  - Хиральная связь swirl <-> updraft (F_z <-> F_theta) и отношение |F_z|/|F_theta| = cot(beta)
  - Условие фазового (брэгговского) синхронизма резьбы с изгибными модами Кельвина
  - Замкнутый оптимум композитного критерия J(beta) = w_lat*Gamma_xx + w_z*eta_heave + w_chi*chi

Запуск: python3 research/screw_thread_analysis.py
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

PI_A = math.pi / 1200.0
PI_L = math.pi / 30.0
N_STATIONS = 30
COUPLET_SEPARATION_M = 107.3723262340948
AZIMUTHAL_SHEAR_S1 = 0.43307248367349316
RHO_REF = 1.15

R0 = COUPLET_SEPARATION_M / 2.0
V0 = AZIMUTHAL_SHEAR_S1 * R0
H0 = math.pi * R0
RM_RATIO = 1.0 + PI_L / 2.0
RM = R0 * RM_RATIO
STARTS = 3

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


def screw_geometry(n_theta: float, starts: int = STARTS) -> dict:
    sin_b = min(1.0, starts / max(n_theta, 1e-12))
    cos2 = max(0.0, 1.0 - sin_b * sin_b)
    cos_b = math.sqrt(cos2)
    beta = math.asin(sin_b)

    # Дифференциальная геометрия Френе-Серре на цилиндре радиуса r_m
    kappa = cos2 / RM                    # кривизна, м^-1
    tau_h = (sin_b * cos_b) / RM         # кручение, м^-1
    chi = sin_b * cos_b                  # безразмерное кручение r_m * tau_h
    lancret_ratio = math.tan(beta) if cos_b > 1e-12 else None

    # Шаг и число витков (точное совпадение с needles.ts)
    n_turns = 0.0 if sin_b >= 1.0 else cos_b / sin_b / (2.0 * RM_RATIO)
    pitch_m = None if n_turns <= 0 else H0 / n_turns

    # Точная проверка сохранения длины/массы стали
    L_thread_total = starts * H0 / sin_b
    L_needles_total = N_STATIONS * n_theta * (PI_L * R0)
    mass_rel_err = abs(L_thread_total - L_needles_total) / L_needles_total

    # 3D-проектор P_perp(beta) в цилиндрическом базисе
    gamma_xx = 1.0 - 0.5 * cos2
    eta_lat = 2.0 - cos2
    eta_heave = cos2
    force_ratio_fz_ftheta = (cos_b / sin_b) if sin_b > 1e-12 else None  # cot(beta)

    # Брэгговское волновое число резьбы и резонансная мода Кельвина
    k_helix = (starts * cos_b / sin_b) / RM
    n_kelvin_res = 2.0 * starts * n_turns

    return {
        "n_theta": n_theta,
        "starts": starts,
        "beta_deg": math.degrees(beta),
        "sin_beta": sin_b,
        "cos_beta": cos_b,
        "curvature_m1": kappa,
        "torsion_m1": tau_h,
        "dimensionless_torsion_chi": chi,
        "lancret_tau_over_kappa": lancret_ratio,
        "n_turns": n_turns,
        "pitch_m": pitch_m,
        "pitch_over_D": None if pitch_m is None else pitch_m / (2.0 * R0),
        "L_thread_total_m": L_thread_total,
        "L_needles_total_m": L_needles_total,
        "steel_length_rel_err": mass_rel_err,
        "gamma_xx_lateral": gamma_xx,
        "eta_lat": eta_lat,
        "eta_heave": eta_heave,
        "trace_invariant": eta_lat + eta_heave,
        "fz_over_ftheta_cot_beta": force_ratio_fz_ftheta,
        "k_helix_m1": k_helix,
        "kelvin_resonant_mode_n": n_kelvin_res,
    }


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    data_dir = root / "data"
    plots_dir = root / "plots"
    data_dir.mkdir(parents=True, exist_ok=True)
    plots_dir.mkdir(parents=True, exist_ok=True)

    # 1. Таблица по ключевым n_theta
    table = [screw_geometry(n) for n in [3, 4, 5, 6, 8, 12, 24, 1200]]

    # 2. Замкнутый оптимум композитного критерия:
    #    J(beta) = w_lat * (1 - 0.5 cos^2 b) + w_z * cos^2 b + w_chi * sin b cos b
    #    dJ/dbeta = (w_lat/2 - w_z) sin(2b) + w_chi cos(2b) = 0
    #    => tan(2*beta*) = w_chi / (w_z - w_lat/2)
    def opt_angle(w_lat: float, w_z: float, w_chi: float) -> dict:
        denom = w_z - 0.5 * w_lat
        if abs(denom) < 1e-12 and w_chi > 0:
            b_star = math.pi / 4.0
        else:
            two_b = math.atan2(w_chi, denom)
            if two_b < 0:
                two_b += math.pi
            b_star = 0.5 * two_b
        sin_b = math.sin(b_star)
        return {
            "weights": {"w_lat": w_lat, "w_z": w_z, "w_chi": w_chi},
            "beta_star_deg": math.degrees(b_star),
            "n_theta_star": STARTS / sin_b if sin_b > 1e-9 else None,
            "chi_star": math.sin(b_star) * math.cos(b_star),
            "gamma_xx_star": 1.0 - 0.5 * math.cos(b_star) ** 2,
            "eta_heave_star": math.cos(b_star) ** 2,
        }

    optima = {
        "pure_chirality": opt_angle(0.0, 0.0, 1.0),
        "balanced_1_1_1": opt_angle(1.0, 1.0, 1.0),
        "lateral_priority_2_1_1": opt_angle(2.0, 1.0, 1.0),
        "heave_priority_1_2_1": opt_angle(1.0, 2.0, 1.0),
    }

    # 3. Угловая скорость и тангенциальная скорость вихря на радиусе резьбы r_m
    x_rm = RM / R0
    v_rankine_rm = V0 / x_rm
    c_lo = 1.0 - math.exp(-1.0)
    v_lo_rm = V0 * (1.0 - math.exp(-x_rm * x_rm)) / (c_lo * x_rm)

    # 4. Визуализация 4 панелей
    beta_deg = np.linspace(1.0, 89.5, 400)
    beta = np.radians(beta_deg)
    sin_b = np.sin(beta)
    cos_b = np.cos(beta)

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2))
    ax1, ax2, ax3, ax4 = axes.ravel()

    # Панель 1: Кривизна и кручение Френе-Серре (нормированы на 1/r_m)
    ax1.plot(beta_deg, cos_b**2, color="#2e4a62", lw=2.2, label=r"Кривизна $r_m\kappa = \cos^2\beta$")
    ax1.plot(beta_deg, sin_b * cos_b, color="#2f7d73", lw=2.2, label=r"Кручение $r_m\tau_h = \chi = \frac{1}{2}\sin 2\beta$")
    ax1.axvline(48.5904, color="#b23a48", ls=":", lw=1.6, label=r"$n_\theta = 4$ ($\beta \approx 48{,}6°$)")
    ax1.set_xlabel("Угол подъёма резьбы β, град")
    ax1.set_ylabel("Безразмерные величины")
    ax1.set_title("1. Геометрия Френе–Серре винтовой нити")
    ax1.legend(fontsize=8.2)

    # Панель 2: Отношение индуцированной осевой силы к азимутальному сопротивлению
    cot_b = cos_b / sin_b
    ax2.plot(beta_deg, cot_b, color="#c98a4b", lw=2.3, label=r"$|F_z^{(\mathrm{инд})}| / |F_\theta| = \cot\beta$")
    ax2.axvline(48.5904, color="#b23a48", ls=":", lw=1.6, label=rf"$n_\theta = 4$: $\cot\beta = {math.cos(math.asin(0.75))/0.75:.3f}$")
    ax2.axhline(1.0, color="#6f7782", ls="--", lw=1.2, label=r"$\beta = 45°$ (паритет $F_z = F_\theta$)")
    ax2.set_yscale("log")
    ax2.set_xlabel("Угол подъёма резьбы β, град")
    ax2.set_ylabel("Отношение сил (лог. шкала)")
    ax2.set_title("2. Перекрёстная связь закрутки и тяги")
    ax2.legend(fontsize=8.2)

    # Панель 3: Резонансная мода Кельвина n_res = 2*s*n_turns
    n_turns_arr = (cos_b / sin_b) / (2.0 * RM_RATIO)
    n_res_arr = 2.0 * STARTS * n_turns_arr
    ax3.plot(beta_deg, n_res_arr, color="#2e4a62", lw=2.2, label=r"$n_{\mathrm{res}}(\beta) = 2s\,n_{\mathrm{turns}}$")
    ax3.axvline(48.5904, color="#b23a48", ls=":", lw=1.6, label=r"$n_\theta = 4$: $n_{\mathrm{res}} \approx 2{,}51$")
    for k in [1, 2, 3, 5, 10]:
        ax3.axhline(k, color="#6f7782", ls="--", lw=0.7, alpha=0.5)
    ax3.set_yscale("log")
    ax3.set_xlabel("Угол подъёма резьбы β, град")
    ax3.set_ylabel("Резонансная мода Кельвина n (лог.)")
    ax3.set_title("3. Фазовый синхронизм резьбы с модами Кельвина")
    ax3.legend(fontsize=8.2)

    # Панель 4: Парето-кривая (Gamma_xx, eta_heave) окрашенная по хиральности chi
    gxx = 1.0 - 0.5 * cos_b**2
    ehe = cos_b**2
    sc_plot = ax4.scatter(gxx, ehe, c=sin_b * cos_b, cmap="viridis", s=16, lw=0)
    b4 = math.asin(0.75)
    ax4.plot([1.0 - 0.5 * math.cos(b4) ** 2], [math.cos(b4) ** 2], "o", color="#b23a48", ms=9, label=r"$n_\theta = 4$ ($\chi = 0{,}496$)")
    b_bal = math.radians(optima["balanced_1_1_1"]["beta_star_deg"])
    ax4.plot([1.0 - 0.5 * math.cos(b_bal) ** 2], [math.cos(b_bal) ** 2], "s", color="#c98a4b", ms=8, label=rf"Баланс (1:1:1): $\beta^*={optima['balanced_1_1_1']['beta_star_deg']:.1f}°$")
    cb = fig.colorbar(sc_plot, ax=ax4)
    cb.set_label("Хиральность χ = sin β cos β")
    ax4.set_xlabel(r"Поперечный коэффициент $\Gamma_{xx}$")
    ax4.set_ylabel(r"Вертикальный коэффициент $\eta_{\mathrm{heave}}$")
    ax4.set_title("4. Парето-фронт резьбы (след 2Γₓₓ + η = 2)")
    ax4.legend(fontsize=8.0, loc="lower left")

    fig.suptitle("Продвинутая математика 3-заходной резьбы винта (tornado-lab, screwLayout)", y=1.01, fontsize=13, fontweight="bold")
    fig.savefig(plots_dir / "06_screw_thread_advanced.png")
    plt.close(fig)

    out = {
        "radius_rm_m": RM,
        "rm_over_R0": RM_RATIO,
        "v_rankine_at_rm_ms": v_rankine_rm,
        "v_lamb_oseen_at_rm_ms": v_lo_rm,
        "table": table,
        "optima": optima,
    }
    (data_dir / "screw_thread_advanced.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print("Saved data/screw_thread_advanced.json and plots/06_screw_thread_advanced.png")
    for row in table:
        if row["n_theta"] in (3, 4, 8, 12):
            print(
                f"n={row['n_theta']:>2}: beta={row['beta_deg']:5.2f}°, "
                f"kappa={row['curvature_m1']:.5f}, tau={row['torsion_m1']:.5f}, "
                f"cot={row['fz_over_ftheta_cot_beta']:.3f}, n_res={row['kelvin_resonant_mode_n']:.2f}, "
                f"steel_err={row['steel_length_rel_err']:.2e}"
            )
    print("Optima:", {k: (round(v["beta_star_deg"], 2), round(v["n_theta_star"], 2)) for k, v in optima.items()})


if __name__ == "__main__":
    main()
