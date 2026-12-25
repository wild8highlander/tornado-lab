"""Прогон модуля подъёма пылевого облака, вязкости, силы, давления и утончения ствола."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from master_lab.config import ControlVector
from master_lab.debris_lift_module import DebrisLiftConfig, compute_rivet_lift_profiles

RESULTS_DIR = ROOT / "results"


def plot_debris_lift(res: dict, out_path: Path) -> None:
    R = res["R"]
    Z = res["Z"]
    z_1d = Z[:, 0]

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 5.2), sharey=True)
    fig.patch.set_facecolor("#F7F9FC")

    # 1. Пылевое облако C_dust(r,z) + сравнение r_c до/после утончения внизу
    ax = axes[0]
    im0 = ax.contourf(R, Z, res["c_dust"], levels=22, cmap="YlOrBr")
    ax.plot(res["r_c_orig_z"], z_1d, color="#1D3557", ls="--", lw=2.0, label=r"$r_c(z)$ исходный")
    ax.plot(res["r_c_thinned_z"], z_1d, color="#E63946", lw=2.4, label=r"$r_c(z)$ утончённый")
    ax.set_title("Пылевое облако $C_{\\mathrm{dust}}(r,z)$ и утончение ствола", fontsize=10.5, fontweight="bold")
    ax.set_xlabel("Радиус r (м)")
    ax.set_ylabel("Высота z (м)")
    ax.legend(loc="upper right", fontsize=8, framealpha=0.9)
    fig.colorbar(im0, ax=ax, shrink=0.86)

    # 2. Эффективная вязкость ν_eff(r,z)
    ax = axes[1]
    im1 = ax.contourf(R, Z, res["nu_eff"], levels=22, cmap="viridis")
    ax.plot(res["r_c_thinned_z"], z_1d, color="white", ls="--", lw=1.6)
    ax.set_title(r"Эффективная вязкость смеси $\nu_{\mathrm{eff}}(r,z)$ (м²/с)", fontsize=10.5, fontweight="bold")
    ax.set_xlabel("Радиус r (м)")
    fig.colorbar(im1, ax=ax, shrink=0.86)

    # 3. Профили подъёмной силы и перераспределения давления по высоте
    ax = axes[2]
    ax.plot(res["dp_lift_axis_z"], z_1d, color="#2A9D8F", lw=2.4, label=r"$\delta p_{\mathrm{lift}}(0, z)$ (Па)")
    ax.axvline(0.0, color="black", ls=":", lw=1.2)
    ax.set_title(r"Перераспределение давления $\delta p_{\mathrm{lift}}$ и сила $F_{\mathrm{lift}}$", fontsize=10.5, fontweight="bold")
    ax.set_xlabel(r"Сдвиг давления $\delta p_{\mathrm{lift}}$ (Па)")
    ax.grid(alpha=0.3)

    ax_top = ax.twiny()
    ax_top.plot(res["F_lift_z_max"], z_1d, color="#E76F51", ls="--", lw=2.2, label=r"$\max_r F_{\mathrm{lift}}(z)$ (м/с²)")
    ax_top.set_xlabel(r"Подъёмное ускорение $F_{\mathrm{lift}}$ (м/с²)", color="#E76F51")
    ax_top.tick_params(axis="x", labelcolor="#E76F51")

    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax_top.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, loc="lower right", fontsize=8)

    fig.suptitle(
        "Иглы-«заклёпки и винты»: подъём частиц, вязкости, силы и давления вверх с утончением низа ствола",
        fontsize=12, fontweight="bold", y=0.99,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    cfg = ControlVector(cone_mode="smooth_tanh", cyl_enabled=True, pierce_enabled=True)
    dcfg = DebrisLiftConfig()
    r_1d = np.linspace(0.0, cfg.domain_radius_m, cfg.nr)
    z_1d = np.linspace(0.0, cfg.z_top_m, cfg.nz)

    res = compute_rivet_lift_profiles(r_1d, z_1d, cfg, dcfg)
    plot_debris_lift(res, RESULTS_DIR / "07_debris_cloud_and_throat_thinning.png")

    protocol = {
        "honesty_notice": (
            "Модуль параметризует физическую гипотезу подъёма частиц, роста эффективной вязкости "
            "суспензии (аналог поправки Эйнштейна), подъёмной силы и утончения нижнего ствола. "
            "Коэффициенты подлежат калибровке по реальным данным радаров и WEH-сигнатуре."
        ),
        "metrics": res["metrics"],
    }
    (RESULTS_DIR / "debris_lift_protocol.json").write_text(
        json.dumps(protocol, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    m = res["metrics"]
    print("=== ГОТОВО: debris_lift_protocol.json ===")
    print(f"Радиус ствола у земли:  {m['r_c_ground_orig_m']:.1f} м -> {m['r_c_ground_thinned_m']:.1f} м (утончение {m['throat_thinning_pct']:.1f}%)")
    print(f"Рост вязкости смеси:    {m['nu_base_m2s']:.2f} -> {m['nu_eff_max_m2s']:.2f} м²/с (+{m['nu_increase_pct']:.1f}%)")
    print(f"Макс. подъёмная сила:   {m['F_lift_max_ms2']:.2f} м/с²")
    print(f"Сдвиг давления низ/верх: {m['dp_lift_ground_pa']:.1f} Па -> {m['dp_lift_top_pa']:.1f} Па")
    print(f"WEH (ось / пыл. кольцо): {m['weh_axis_to_ring_ratio']:.3f} (< 1 = глаз слабого эха)")


if __name__ == "__main__":
    main()
