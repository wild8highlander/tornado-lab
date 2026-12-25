"""Прогон полной проверки всех трёх законов Ньютона на сопряжённой 6N-матрице."""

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
from master_lab.mirror_hyperbolas import HyperbolaConfig
from master_lab.lab_3d import assemble_full_3d_state
from master_lab.newton_balance import (
    audit_newton_first_law,
    audit_newton_second_law_axis_loads,
    audit_newton_third_law,
    build_coupled_air_debris_matrix_6n,
    compute_coupled_spectrum,
)

RESULTS_DIR = ROOT / "results"


def plot_newton_audit(law1: dict, law2: dict, law3: dict, spec6n: dict, out_path: Path) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.9))
    fig.patch.set_facecolor("#F7F9FC")

    # 1. Декомпозиция нагрузок по осям x, y, z (2-й закон Ньютона)
    ax = axes[0]
    cats = ["advection_and_hyperbola", "pressure_gradient", "viscous_diffusion", "coriolis", "needles_drag"]
    labels = ["Адвекция /\nгиперболы", "Градиент\nдавления", "Вязкость", "Кориолис", "Иглы /\nчастицы"]
    x_pos = np.arange(len(cats))
    w = 0.25
    ax.bar(x_pos - w, [law2["x"][c] for c in cats], width=w, color="#1D3557", label="Ось X")
    ax.bar(x_pos,     [law2["y"][c] for c in cats], width=w, color="#2A9D8F", label="Ось Y")
    ax.bar(x_pos + w, [law2["z"][c] for c in cats], width=w, color="#E76F51", label="Ось Z")
    ax.set_xticks(x_pos)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_yscale("log")
    ax.set_title("2-й закон: RMS-нагрузки по осям (м/с²)", fontsize=10.5, fontweight="bold")
    ax.set_ylabel("log₁₀(RMS ускорения)")
    ax.grid(axis="y", alpha=0.3)
    ax.legend(fontsize=8)

    # 2. Невязки 1-го и 3-го законов по осям (машинный ноль!)
    ax = axes[1]
    axes_lbl = ["X", "Y", "Z"]
    xpos = np.arange(3)
    r1 = [max(law1["axis_linf_residual"][a], 1e-18) for a in ("x", "y", "z")]
    r3 = [max(law3["axis_action_reaction_residual"][a], 1e-18) for a in ("x", "y", "z")]
    ax.bar(xpos - 0.18, r1, width=0.34, color="#457B9D", label="1-й закон: инерция")
    ax.bar(xpos + 0.18, r3, width=0.34, color="#E63946", label="3-й закон: F_ab + F_ba")
    ax.set_xticks(xpos)
    ax.set_xticklabels(axes_lbl)
    ax.set_yscale("log")
    ax.set_ylim(1e-19, 1e-10)
    ax.axhline(1e-13, color="black", ls="--", lw=1.2, label="Порог точности (1e-13)")
    ax.set_title("1-й и 3-й законы: невязки по осям", fontsize=10.5, fontweight="bold")
    ax.set_ylabel("Макс. невязка (log-шкала)")
    ax.grid(axis="y", alpha=0.3)
    ax.legend(fontsize=8)

    # 3. Спектр сопряжённой 6N-матрицы «воздух ↔ частицы»
    ax = axes[2]
    ax.scatter(
        spec6n["eigenvalues_real"], spec6n["eigenvalues_imag"],
        s=60, color="#264653", label=f"6N спектр (σ_max={spec6n['leading_abscissa_s1']:.4f} с⁻¹)"
    )
    ax.axvline(0.0, color="black", ls="--", lw=1.2)
    ax.set_title(f"Спектр 6N-матрицы ({spec6n['matrix_shape'][0]}×{spec6n['matrix_shape'][1]})", fontsize=10.5, fontweight="bold")
    ax.set_xlabel(r"$\mathrm{Re}(\lambda)$ (с⁻¹)")
    ax.set_ylabel(r"$\mathrm{Im}(\lambda)$ (с⁻¹)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)

    fig.suptitle(
        "Аудит всех трёх законов Ньютона на сопряжённой 6N решёточной матрице торнадо",
        fontsize=12, fontweight="bold", y=0.99,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    cfg = ControlVector(cone_mode="smooth_tanh", cyl_enabled=True, pierce_enabled=True)
    hcfg = HyperbolaConfig(strain_rate_s1=0.014, angle_deg=15.0, crosswind_drift_x_ms=1.5, z_top_m=cfg.z_top_m, R_pierce_m=cfg.R_pierce_m)

    state_3d = assemble_full_3d_state(cfg, hcfg, nx=8, ny=8, nz=6)
    coupled = build_coupled_air_debris_matrix_6n(state_3d, cfg)

    law1 = audit_newton_first_law(nx=6, ny=6, nz=5)
    law2 = audit_newton_second_law_axis_loads(state_3d, cfg)
    law3 = audit_newton_third_law(coupled["K_pair"], coupled["n_nodes"])
    spec6n = compute_coupled_spectrum(coupled["M_6n"], k_eigs=8)

    plot_newton_audit(law1, law2, law3, spec6n, RESULTS_DIR / "08_newton_three_laws_audit.png")

    protocol = {
        "law1_inertia": law1,
        "law2_axis_load_decomposition_ms2": law2,
        "law3_action_reaction": law3,
        "coupled_6n_spectrum": spec6n,
    }
    (RESULTS_DIR / "newton_audit_protocol.json").write_text(
        json.dumps(protocol, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    print("=== ГОТОВО: newton_audit_protocol.json ===")
    print(f"1-й закон (инерция):    max_res={law1['max_residual']:.3e} | passed={law1['passed']}")
    print(f"3-й закон (F_ab+F_ba):  max_res={law3['max_pair_residual']:.3e} | col_sum={law3['max_column_sum_residual']:.3e} | passed={law3['passed']}")
    print(f"6N матрица:             {spec6n['matrix_shape'][0]}×{spec6n['matrix_shape'][1]}, nonzeros={spec6n['nonzeros']}, σ_max={spec6n['leading_abscissa_s1']:.5f} с⁻¹, eig_res={spec6n['leading_eig_residual']:.2e}")


if __name__ == "__main__":
    main()
