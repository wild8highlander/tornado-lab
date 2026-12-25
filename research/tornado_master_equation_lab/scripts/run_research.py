"""Полный воспроизводимый прогон исследования мастер-формулы торнадо.

Сравнивает 3 конфигурации:
  1. cylinder           — исходный вертикальный цилиндр (без бокового и пронзающего)
  2. cone_lateral_cyl   — конический ствол + оператор бокового цилиндра S_cyl
  3. full_counterflow   — конус + S_cyl + пронзающий цилиндр S_pierce + иглы (π/30, π/1200)

Дополнительно проводит честный свип чувствительности по углу закрутки вокруг π/30 и π/1200,
чтобы объективно показать, есть ли резонансный пик или отклик монотонно гладкий.
"""

from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from master_lab.config import (
    ControlVector,
    THETA_NEEDLE_MACRO_RAD,
    THETA_NEEDLE_MICRO_RAD,
)
from master_lab.master_equation import (
    evaluate_si_conical_master,
    evaluate_needle_twist_summary,
)
from master_lab.needles_twist import (
    needle_twist_effect_metric,
    nucleation_sites_list,
    parabolic_needle_tracks,
)


RESULTS_DIR = ROOT / "results"


def plot_cone_and_cylinders(full_res: dict, out_path: Path) -> None:
    """2D-разрез (r, z): тангенциальная скорость, давление, воронка и встречные потоки."""
    R = full_res["R"]
    Z = full_res["Z"]
    r_1d = full_res["r_1d"]
    z_1d = full_res["z_1d"]

    fig, axes = plt.subplots(1, 3, figsize=(15, 5.2), sharey=True)
    fig.patch.set_facecolor("#F7F9FC")

    # 1. u_theta + контуры r_c(z) и R_funnel(z)
    ax = axes[0]
    im0 = ax.contourf(R, Z, full_res["u_theta_total"], levels=24, cmap="viridis")
    ax.plot(full_res["cone"]["r_c"][:, 0], z_1d, color="#FF6B35", lw=2.3, label=r"$r_c(z)$ (ядро конуса)")
    rf = full_res["r_funnel"]
    ax.plot(rf, z_1d, color="#FFFFFF", ls="--", lw=2.0, label=r"$R_{\mathrm{funnel}}(z)$ (LCL)")
    ax.axvline(220.0, color="#A8DADC", ls=":", lw=1.6, label=r"$R_{\mathrm{cyl}}$ (бок. цилиндр)")
    ax.set_title(r"Тангенциальная скорость $u_\theta$ (м/с)", fontsize=11, fontweight="bold")
    ax.set_xlabel("Радиус r (м)")
    ax.set_ylabel("Высота z (м)")
    ax.legend(loc="upper right", fontsize=8, framealpha=0.88)
    fig.colorbar(im0, ax=ax, shrink=0.86)

    # 2. Вертикальная скорость u_z (разнонаправленные потоки)
    ax = axes[1]
    vmax = max(abs(np.min(full_res["u_z_total"])), abs(np.max(full_res["u_z_total"])))
    im1 = ax.contourf(
        R, Z, full_res["u_z_total"], levels=np.linspace(-vmax, vmax, 25), cmap="RdBu_r"
    )
    ax.contour(R, Z, full_res["u_z_total"], levels=[0.0], colors="black", linewidths=1.5)
    ax.plot(full_res["cone"]["r_c"][:, 0], z_1d, color="#222222", ls="--", lw=1.3)
    ax.set_title(r"Вертикальный поток $u_z$ (встречные фазы)", fontsize=11, fontweight="bold")
    ax.set_xlabel("Радиус r (м)")
    fig.colorbar(im1, ax=ax, shrink=0.86)

    # 3. Циклострофический перепад давления Δp(r,z) и огибающая бокового цилиндра
    ax = axes[2]
    im2 = ax.contourf(R, Z, full_res["cone"]["delta_p"], levels=24, cmap="plasma_r")
    ax.contour(
        R, Z, full_res["cyl"]["envelope"], levels=[0.3, 0.6, 0.85], colors="white", linewidths=1.2
    )
    ax.set_title(r"Перепад давления $\Delta p(r,z)$ (Па) и $W_{\mathrm{cyl}}$", fontsize=11, fontweight="bold")
    ax.set_xlabel("Радиус r (м)")
    fig.colorbar(im2, ax=ax, shrink=0.86)

    fig.suptitle(
        "Доработанная мастер-формула торнадо: конус + боковой цилиндр + пронзающий нисходящий канал",
        fontsize=12.5,
        fontweight="bold",
        y=0.99,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def plot_parabolic_needles_3d(cfg: ControlVector, out_path: Path) -> None:
    """3D-схема параболических восходящих игл («заклёпки») и очагов пыли/капель."""
    tracks = parabolic_needle_tracks(cfg)
    sites = nucleation_sites_list(cfg)

    fig = plt.figure(figsize=(8.6, 6.8))
    fig.patch.set_facecolor("#F7F9FC")
    ax = fig.add_subplot(111, projection="3d")

    # Коническая оболочка ядра (полупрозрачная)
    theta = np.linspace(0, 2 * math.pi, 40)
    z_surf = np.linspace(0, cfg.z_top_m, 25)
    TH, ZS = np.meshgrid(theta, z_surf)
    RC = cfg.r0_m + (cfg.alpha_c + cfg.cyl_cone_coupling * cfg.u_inflow_ms) * ZS * (
        0.35 + 0.65 * np.tanh(ZS / cfg.z_trans_m)
    )
    ax.plot_surface(
        RC * np.cos(TH), RC * np.sin(TH), ZS, color="#457B9D", alpha=0.14, linewidth=0
    )

    # Параболические ветви игл
    colors = ["#E63946", "#1D3557", "#F4A261", "#2A9D8F"]
    for tr in tracks:
        c = colors[tr["branch_id"] % len(colors)]
        ax.plot(
            tr["x"],
            tr["y"],
            tr["z"],
            color=c,
            lw=2.1,
            label=f"Ветвь {tr['branch_id']+1} (Γ={tr['gamma']:.0f})",
        )

    # Точечные очаги завихрений: π/30 и π/1200
    m = sites["is_macro"]
    ax.scatter(
        sites["x"][m], sites["y"][m], sites["z"][m],
        c="#E76F51", s=46, marker="o", label=r"Очаги $\theta=\pi/30$ (6.0°)"
    )
    ax.scatter(
        sites["x"][~m], sites["y"][~m], sites["z"][~m],
        c="#264653", s=34, marker="^", label=r"Очаги $\theta=\pi/1200$ (0.15°)"
    )

    # Ось пронзающего нисходящего канала
    ax.plot([0, 0], [0, 0], [cfg.z_top_m, 0], color="black", lw=2.0, ls="--", label="Ось нисходящего канала")

    ax.set_title("Параболические иглы-заклёпки и очаги завихрений вокруг конуса", fontsize=11.5, fontweight="bold")
    ax.set_xlabel("x (м)")
    ax.set_ylabel("y (м)")
    ax.set_zlabel("z (м)")
    ax.legend(loc="upper left", fontsize=8)
    ax.view_init(elev=22, azim=38)
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def run_twist_sensitivity_sweep(cfg: ControlVector, csv_path: Path, png_path: Path) -> dict:
    """Честный свип по углу поворота θ: проверяем π/30 и π/1200 на фоне соседних углов."""
    macro_range = np.linspace(math.pi / 60.0, math.pi / 15.0, 25)
    micro_range = np.linspace(math.pi / 2400.0, math.pi / 600.0, 25)

    rows = []
    macro_mags = []
    for ang in macro_range:
        m = needle_twist_effect_metric(float(ang), cfg)
        rows.append({"band": "macro_around_pi_30", **m})
        macro_mags.append(m["rel_kick_magnitude"])

    micro_mags = []
    for ang in micro_range:
        m = needle_twist_effect_metric(float(ang), cfg)
        rows.append({"band": "micro_around_pi_1200", **m})
        micro_mags.append(m["rel_kick_magnitude"])

    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f, fieldnames=["band", "theta_rad", "theta_deg", "rel_kick_magnitude", "max_rel_norm_drift"]
        )
        writer.writeheader()
        writer.writerows(rows)

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.4))
    fig.patch.set_facecolor("#F7F9FC")

    axes[0].plot(np.degrees(macro_range), macro_mags, color="#E76F51", lw=2.2)
    axes[0].axvline(math.degrees(THETA_NEEDLE_MACRO_RAD), color="black", ls="--", lw=1.4, label=r"$\pi/30 = 6.0^\circ$")
    axes[0].set_title(r"Чувствительность вокруг $\pi/30$", fontsize=11, fontweight="bold")
    axes[0].set_xlabel("Угол поворота (град)")
    axes[0].set_ylabel("Отн. величина импульса поворота")
    axes[0].grid(alpha=0.3)
    axes[0].legend()

    axes[1].plot(np.degrees(micro_range), micro_mags, color="#2A9D8F", lw=2.2)
    axes[1].axvline(math.degrees(THETA_NEEDLE_MICRO_RAD), color="black", ls="--", lw=1.4, label=r"$\pi/1200 = 0.15^\circ$")
    axes[1].set_title(r"Чувствительность вокруг $\pi/1200$", fontsize=11, fontweight="bold")
    axes[1].set_xlabel("Угол поворота (град)")
    axes[1].grid(alpha=0.3)
    axes[1].legend()

    fig.suptitle(
        "Проверка гипотезы угловых масштабов: монотонный линейный отклик без искусственного резонанса",
        fontsize=11.5,
        fontweight="bold",
        y=0.99,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(png_path, dpi=150, bbox_inches="tight")
    plt.close(fig)

    return {
        "note": "Отклик оператора Родрига по углу линеен (при малых углах ~ sin θ). Особые значения π/30 и π/1200 сами по себе не создают математического резонанса — это проверяемые физические гипотезы масштаба.",
        "macro_exact": needle_twist_effect_metric(THETA_NEEDLE_MACRO_RAD, cfg),
        "micro_exact": needle_twist_effect_metric(THETA_NEEDLE_MICRO_RAD, cfg),
    }


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    cfg_cyl = ControlVector(cone_mode="cylinder", cyl_enabled=False, pierce_enabled=False)
    cfg_cone = ControlVector(cone_mode="smooth_tanh", cyl_enabled=True, pierce_enabled=False)
    cfg_full = ControlVector(cone_mode="smooth_tanh", cyl_enabled=True, pierce_enabled=True)

    res_cyl = evaluate_si_conical_master(cfg_cyl)
    res_cone = evaluate_si_conical_master(cfg_cone)
    res_full = evaluate_si_conical_master(cfg_full)
    needle_diag = evaluate_needle_twist_summary(cfg_full)

    plot_cone_and_cylinders(res_full, RESULTS_DIR / "01_cone_and_lateral_cylinder.png")
    plot_parabolic_needles_3d(cfg_full, RESULTS_DIR / "02_needles_parabolic_3d.png")
    sweep_info = run_twist_sensitivity_sweep(
        cfg_full,
        RESULTS_DIR / "twist_sensitivity.csv",
        RESULTS_DIR / "03_twist_angle_sensitivity.png",
    )

    protocol = {
        "honesty_notice": (
            "Протокол разделяет точные математические тождества (циклострофический баланс, "
            "исправленная завихренность ζ(0)=2√e·u_max/r_c, сохранение нормы Родрига, бездивергентность ∇×A) "
            "и исследовательские гипотезы (боковой цилиндр S_cyl, пронзающий канал S_pierce, "
            "углы π/30 и π/1200). Это НЕ валидированный прогноз реального торнадо."
        ),
        "configurations": {
            "cylinder_baseline": res_cyl["metrics"],
            "cone_plus_lateral_cylinder": res_cone["metrics"],
            "full_cone_lateral_pierce_needles": res_full["metrics"],
        },
        "needle_twist_3d": needle_diag,
        "twist_sensitivity": sweep_info,
    }

    proto_path = RESULTS_DIR / "research_protocol.json"
    proto_path.write_text(json.dumps(protocol, ensure_ascii=False, indent=2), encoding="utf-8")

    print("=== ГОТОВО: research_protocol.json ===")
    print(f"ζ(0) численная:             {res_full['metrics']['zeta_axis_num_s1']:.4f} с⁻¹")
    print(f"ζ(0) точная (2√e·u/r_c):    {res_full['metrics']['zeta_axis_exact_sqrt_e_s1']:.4f} с⁻¹ (ошибка {res_full['metrics']['zeta_exact_rel_err']:.2%})")
    print(f"ζ(0) старый PDF (2·u/r_c):  {res_full['metrics']['zeta_axis_legacy_no_sqrt_e_s1']:.4f} с⁻¹ (ошибка {res_full['metrics']['zeta_legacy_rel_err']:.2%})")
    print(f"Радиус ядра у земли / верх: {res_full['metrics']['r_c_ground_m']:.1f} м -> {res_full['metrics']['r_c_top_m']:.1f} м")
    print(f"Эфф. угол раскрытия конуса: {res_full['metrics']['cone_angle_eff_deg']:.2f}°")
    print(f"Доля встречных потоков:     {res_full['metrics']['counterflow_area_fraction']:.2%}")
    print(f"3D ||∇·δu||/||∇δu|| (иглы): {needle_diag['needle_3d_div_to_grad_ratio']:.3e}")


if __name__ == "__main__":
    main()
