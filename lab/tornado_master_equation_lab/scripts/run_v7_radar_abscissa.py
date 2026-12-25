"""Прогон v7: проверка удержания абсциссы роста σ_max на радарных профилях (DOW/RaXPol CSV)."""

from __future__ import annotations

import argparse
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

from master_lab.radar_profile_ingest import (
    evaluate_abscissa_radar_vs_model,
    fit_master_cone_to_radar,
    generate_literature_envelope_csv,
    load_radar_profile_csv,
)

DATA_DIR = ROOT / "data"
RESULTS_DIR = ROOT / "results"


def run_single_profile(label: str, csv_path: Path, is_synthetic: bool) -> dict:
    data = load_radar_profile_csv(csv_path)
    fit = fit_master_cone_to_radar(data, z_trans_m=20.0)
    cmp = evaluate_abscissa_radar_vs_model(data, fit, nx=8, ny=8, nz=9, z_trans_m=20.0)
    return {
        "label": label,
        "source_file": data["source_file"],
        "is_synthetic_literature_envelope": is_synthetic,
        "fit": fit,
        "abscissa_comparison": cmp,
    }


def plot_v7_results(cases: list[dict], out_path: Path) -> None:
    fig, axes = plt.subplots(1, len(cases), figsize=(6.8 * len(cases), 5.0))
    if len(cases) == 1:
        axes = [axes]
    fig.patch.set_facecolor("#F7F9FC")

    for ax, c in zip(axes, cases):
        ac = c["abscissa_comparison"]
        ax.scatter(
            ac["radar_eigs_real"], ac["radar_eigs_imag"],
            s=65, color="#E63946", marker="o",
            label=f"Профиль ({ac['radar_sigma_max_s1']:.4f} с⁻¹)",
        )
        ax.scatter(
            ac["model_eigs_real"], ac["model_eigs_imag"],
            s=65, color="#2A9D8F", marker="^",
            label=f"Мастер-модель ({ac['model_sigma_max_s1']:.4f} с⁻¹)",
        )
        ax.axvline(0.0, color="black", ls="--", lw=1.2)
        src_tag = "синт. диапазон" if c["is_synthetic_literature_envelope"] else "реальный CSV"
        ax.set_title(
            f"{c['label']} ({src_tag})\nR²={c['fit']['r2']:.3f}, Δσ={ac['abscissa_rel_diff']*100:.1f}%",
            fontsize=10.5, fontweight="bold",
        )
        ax.set_xlabel(r"$\mathrm{Re}(\lambda)$ (с⁻¹)")
        ax.set_ylabel(r"$\mathrm{Im}(\lambda)$ (с⁻¹)")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8.5)

    fig.suptitle(
        "v7: Проверка удержания абсциссы роста σ_max (6N-матрица на сгущённой сетке dz₀)",
        fontsize=12, fontweight="bold", y=0.99,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.92])
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Сверка абсциссы роста σ_max с радарным CSV")
    parser.add_argument("--csv", type=str, default=None, help="Путь к реальному CSV (z_m, r_m, u_theta_ms)")
    args = parser.parse_args()

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    cases = []
    if args.csv:
        cases.append(run_single_profile("Пользовательский DOW/RaXPol", Path(args.csv), is_synthetic=False))
    else:
        p1 = generate_literature_envelope_csv(
            DATA_DIR / "synthetic_spencer_like_envelope.csv",
            r0_m=55.0, alpha_c=0.09, u_max_ms=68.0, w_up_ms=24.0, w_down_ms=-18.0, r_pierce_m=38.0, seed=7,
        )
        p2 = generate_literature_envelope_csv(
            DATA_DIR / "synthetic_el_reno_like_envelope.csv",
            r0_m=85.0, alpha_c=0.14, u_max_ms=98.0, w_up_ms=32.0, w_down_ms=-28.0, r_pierce_m=58.0, seed=19,
        )
        cases.append(run_single_profile("Spencer-класс", p1, is_synthetic=True))
        cases.append(run_single_profile("El-Reno-класс", p2, is_synthetic=True))

    plot_v7_results(cases, RESULTS_DIR / "12_v7_radar_profile_and_abscissa.png")

    protocol = {
        "honesty_notice": (
            "Конвейер готов к приёму реальных CSV-файлов DOW/RaXPol (--csv). "
            "При запуске без --csv используются явно помеченные синтетические эталоны "
            "по опубликованным диапазонам скоростей и радиусов."
        ),
        "cases": cases,
    }
    (RESULTS_DIR / "v7_radar_abscissa_protocol.json").write_text(
        json.dumps(protocol, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    for c in cases:
        f, ac = c["fit"], c["abscissa_comparison"]
        print(
            f"{c['label']:15s} | fit: r0={f['r0_m']:.1f} м, umax={f['u_max_ref_ms']:.1f} м/с, R²={f['r2']:.4f} | "
            f"σ_radar={ac['radar_sigma_max_s1']:.4f} vs σ_model={ac['model_sigma_max_s1']:.4f} "
            f"(Δ={ac['abscissa_rel_diff']*100:.1f}%, holds={ac['abscissa_holds']})"
        )


if __name__ == "__main__":
    main()
