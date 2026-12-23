#!/usr/bin/env python3
"""
Генерация графиков для аналитического исследования tornado-lab.
Запуск: python3 research/generate_plots.py (после full_analysis.py)
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({
    "figure.dpi": 160,
    "savefig.bbox": "tight",
    "font.size": 10,
    "axes.titlesize": 11.5,
    "axes.titleweight": "bold",
    "axes.grid": True,
    "grid.alpha": 0.25,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

COLORS = {
    "copper": "#c98a4b",
    "slate": "#2e4a62",
    "teal": "#2f7d73",
    "crimson": "#b23a48",
    "olive": "#6c7d47",
    "muted": "#6f7782",
    "dark": "#1f242c",
}


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    data = json.loads((root / "data" / "analytical_study_results.json").read_text(encoding="utf-8"))
    plots = root / "plots"
    plots.mkdir(parents=True, exist_ok=True)

    # 1. Масштабная инвариантность и спектр Кельвина
    si = data["scale_invariance"]
    ks = [b["k"] for b in si["kelvin_band"]]
    oms = [b["omega_rads"] for b in si["kelvin_band"]]
    g4 = si["gamma_certified_s1"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))
    ax1.plot(ks, oms, "o-", color=COLORS["copper"], lw=2, label=r"Дискретная мода $\omega_k = \beta|\mu_k|$")
    k_cont = np.linspace(0, max(ks), 100)
    om_cont = 0.5 * 0.43307248367349316 * math.log(1200 / math.pi) * k_cont**2
    ax1.plot(k_cont, om_cont, "--", color=COLORS["slate"], lw=1.4, label=r"Предел $k \ll N$: $\frac{S_\theta}{2}\ln(1/\pi_a)k^2$")
    ax1.axhline(g4, color=COLORS["crimson"], ls=":", lw=1.6, label=rf"$\gamma = {g4*1e3:.3f}\cdot 10^{{-3}}$ с$^{{-1}}$")
    ax1.set_xlabel("Номер изгибной моды k")
    ax1.set_ylabel("Частота / темп затухания, с⁻¹")
    ax1.set_title("Спектр Кельвина и масштаб затухания γ")
    ax1.legend(fontsize=8.5)

    n_vals = np.array([2, 3, 4, 6, 8, 12, 20, 40])
    q_vals = si["q1_quality_factor"] * (4.0 / n_vals)
    ax2.bar([str(n) for n in n_vals], q_vals, color=COLORS["slate"], alpha=0.88)
    ax2.axhline(1.0, color=COLORS["crimson"], ls="--", lw=1.3, label="Граница критического демпфирования (Q₁ = 1)")
    ax2.set_yscale("log")
    ax2.set_xlabel("Число игл на ярус n_θ (при Cₙ = 1)")
    ax2.set_ylabel("Добротность Q₁ = ω₁ / γ (лог. шкала)")
    ax2.set_title("Добротность основной моды изгиба")
    ax2.legend(fontsize=8.5)
    fig.suptitle("1. Иерархия масштабов: слабодемпфированный режим (без зависимости от R_c)", y=1.02)
    fig.savefig(plots / "01_scale_invariance_and_kelvin.png")
    plt.close(fig)

    # 2. Симметрия C_n и золотой шаг
    harm = data["harmonics"]
    ms = np.arange(1, 13)
    x = np.arange(len(ms))
    w = 0.27
    fig, ax = plt.subplots(figsize=(10.5, 4.3))
    y_gold = [harm["n4_golden_458"][str(m)] for m in ms]
    y_align = [harm["n4_aligned_0"][str(m)] for m in ms]
    y_q = [harm["n4_quarter_300"][str(m)] for m in ms]
    ax.bar(x - w, y_align, w, label="Без сдвига (Δθ = 0)", color=COLORS["crimson"], alpha=0.82)
    ax.bar(x, y_q, w, label="Четверть круга (300/1200)", color=COLORS["muted"], alpha=0.82)
    ax.bar(x + w, y_gold, w, label="Золотой шаг (458/1200)", color=COLORS["teal"], alpha=0.92)
    ax.set_xticks(x)
    ax.set_xticklabels([str(m) for m in ms])
    ax.set_xlabel("Азимутальная гармоника m")
    ax.set_ylabel(r"Нормированный мультиполь $|M_m| / (N \cdot n_\theta)$")
    ax.set_title("2. Подавление угловых мультиполей (n_θ = 4, N = 30 ярусов)")
    ax.legend()
    ax.set_ylim(0, 1.08)
    fig.savefig(plots / "02_symmetry_harmonics_golden_step.png")
    plt.close(fig)

    # 3. Винты (3-заходная спираль)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))
    beta_deg = np.linspace(0.5, 90.0, 250)
    beta = np.radians(beta_deg)
    eta_lat = 1.0 + np.sin(beta) ** 2
    eta_heave = np.cos(beta) ** 2
    chi = np.sin(beta) * np.cos(beta)
    ax1.plot(beta_deg, eta_lat, color=COLORS["copper"], lw=2.2, label=r"$\eta_{\mathrm{lat}} = 1 + \sin^2\beta$")
    ax1.plot(beta_deg, eta_heave, color=COLORS["slate"], lw=2.2, label=r"$\eta_{\mathrm{heave}} = \cos^2\beta$")
    ax1.plot(beta_deg, eta_lat + eta_heave, "--", color=COLORS["dark"], lw=1.2, label=r"След $\eta_{\mathrm{lat}} + \eta_{\mathrm{heave}} = 2$")
    ax1.axvline(48.5904, color=COLORS["teal"], ls=":", lw=1.6, label=r"$n_\theta = 4$ ($\beta \approx 48{,}6°$)")
    ax1.set_xlabel("Угол наклона витка β, град")
    ax1.set_ylabel("Коэффициент тензора")
    ax1.set_title("Закон сохранения следа намотки")
    ax1.legend(fontsize=8.2, loc="center left")

    ax2.plot(beta_deg, chi, color=COLORS["teal"], lw=2.4, label=r"$\chi(\beta) = \frac{1}{2}\sin(2\beta)$")
    ax2.axvline(45.0, color=COLORS["muted"], ls="--", lw=1.3, label=r"Максимум $\beta = 45°$ ($\chi = 0{,}5$)")
    b4 = 48.59037789051153
    c4 = math.sin(math.radians(b4)) * math.cos(math.radians(b4))
    ax2.plot([b4], [c4], "o", color=COLORS["crimson"], ms=8, label=rf"$n_\theta = 4$: $\chi = {c4:.4f}$ (99,2%)")
    ax2.set_xlabel("Угол наклона витка β, град")
    ax2.set_ylabel("Хиральная связь χ")
    ax2.set_title("Оптимум хиральности 3-заходной спирали")
    ax2.legend(fontsize=8.2)
    fig.suptitle("3. Идея винтов (screwLayout): перераспределение, а не создание сопротивления", y=1.02)
    fig.savefig(plots / "03_screw_helix_tradeoff.png")
    plt.close(fig)

    # 4. Заклёпки и модальные пороги 2.8
    sc = data["scenarios"]
    names = ["control", "needles_only", "needles_rings", "needles_rings_helix", "all_hypothetical_structures"]
    labels = ["Контроль", "Иглы", "Иглы +\nкольца", "Иглы + кольца\n+ спираль", "Все гипотез.\n(+ заклёпки)"]
    modes = [0, 1, 2, 3]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))
    x = np.arange(len(names))
    bw = 0.2
    pal = [COLORS["crimson"], COLORS["copper"], COLORS["teal"], COLORS["slate"]]
    for i, m in enumerate(modes):
        vals = [sc[n]["growth_rates"][str(m)] for n in names]
        ax1.bar(x + (i - 1.5) * bw, vals, bw, label=f"m = {m}", color=pal[i], alpha=0.9)
    ax1.axhline(0.0, color=COLORS["dark"], lw=1.0)
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=8.3)
    ax1.set_ylabel(r"Темп роста $\sigma_m$")
    ax1.set_title("Спектр мод m = 0..3 по сценариям 2.8")
    ax1.legend(fontsize=8.5, ncol=2)

    # Граница устойчивости m=2 в плоскости (ringToM2, azimuthalFastenerDamping)
    r2m = np.linspace(0, 0.14, 100)
    nu = 0.012
    k = 1.0
    g0 = 0.16
    d2_boundary = np.maximum(0.0, g0 - nu * (k * k + 4.0) + r2m)
    ax2.plot(r2m, d2_boundary, color=COLORS["slate"], lw=2.3, label=r"Граница $\sigma_2 = 0$")
    ax2.fill_between(r2m, d2_boundary, 0.26, color=COLORS["teal"], alpha=0.16, label="Устойчивая область ($\\sigma_2 < 0$)")
    ax2.fill_between(r2m, 0.0, d2_boundary, color=COLORS["crimson"], alpha=0.12, label="Неустойчивая область ($\\sigma_2 > 0$)")
    ax2.plot([0.03], [0.06], "o", color=COLORS["dark"], ms=8, label="Сценарий all_hypothetical (0,03; 0,06)")
    ax2.set_xlabel("Переток ringToM2")
    ax2.set_ylabel("Демпфирование заклёпок d₂")
    ax2.set_title("Порог устойчивости квадрупольной моды m = 2")
    ax2.set_ylim(0, 0.26)
    ax2.legend(fontsize=8.0, loc="upper left")
    fig.suptitle("4. Роль заклёпок / азимутального крепежа в модальном замыкании 2.8", y=1.02)
    fig.savefig(plots / "04_rivets_modal_thresholds.png")
    plt.close(fig)

    # 5. Вихревые вспышки (vortex breakdown / core swelling)
    ts = data["vortex_flares"]["cases_timeseries"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))
    t_min = np.array(ts["baseline_kappa_1.0"]["t"]) / 60.0

    styles = [
        ("baseline_kappa_1.0", "Без вспышки (κ = 1,0)", COLORS["teal"], "-"),
        ("moderate_kappa_1.5_gamma_const", "Умеренная (κ = 1,5, Γ = const)", COLORS["olive"], "--"),
        ("strong_kappa_2.0_gamma_const", "Сильная (κ = 2,0, Γ = const)", COLORS["copper"], "-."),
        ("extreme_kappa_3.0_gamma_const", "Экстремальная (κ = 3,0, Γ = const)", COLORS["crimson"], "-"),
    ]
    for key, label, col, ls in styles:
        ax1.plot(t_min, ts[key]["kappa"], color=col, ls=ls, lw=2.0, label=label)
    ax1.set_xlabel("Время, мин")
    ax1.set_ylabel("Коэффициент утолщения κ(t) = R(t) / R₀")
    ax1.set_title("Профиль вихревой вспышки (распад ядра)")
    ax1.legend(fontsize=8.0)

    for key, label, col, ls in styles:
        ax2.plot(t_min, ts[key]["z_m"], color=col, ls=ls, lw=2.0, label=label)
    ghost = 3.0 * np.array(ts["baseline_kappa_1.0"]["t"])
    ax2.plot(t_min, ghost, ":", color=COLORS["muted"], lw=1.5, label="Голый ствол (Голдстоун, w₀·t)")
    ax2.set_xlabel("Время, мин")
    ax2.set_ylabel("Боковой уход ствола z(t), м")
    ax2.set_title("Реакция бокового сноса (w₀ = 3,0 м/с)")
    ax2.legend(fontsize=7.8)
    fig.suptitle("5. Вихревые вспышки: утолщение ствола ослабляет γ как κ⁻² (при Γ = const)", y=1.02)
    fig.savefig(plots / "05_vortex_breakdown_flare.png")
    plt.close(fig)

    print("Generated 5 plots in", plots)


if __name__ == "__main__":
    main()
