"""Complete run: EM diagnostics + empirical scorecard + comparison plot."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]  # package root (master_lab)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from master_lab.config import ControlVector
from master_lab.master_equation import evaluate_si_conical_master
from master_lab.debris_lift_module import DebrisLiftConfig, compute_rivet_lift_profiles
from master_lab.mirror_hyperbolas import HyperbolaConfig
from master_lab.lab_3d import assemble_full_3d_state
from master_lab.em_diagnostics import EMConfig, compute_em_diagnostics
from master_lab.empirical_benchmark import evaluate_empirical_scorecard

RESULTS_DIR = Path(__file__).resolve().parent / "results"


def plot_em_and_scorecard(r_1d: np.ndarray, z_1d: np.ndarray, em: dict, scorecard: dict, out_path: Path) -> None:
    R, Z = np.meshgrid(r_1d, z_1d)
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 5.0))
    fig.patch.set_facecolor("#F7F9FC")

    # 1. Electric field |E| (kV/m)
    ax = axes[0]
    im0 = ax.contourf(R, Z, em["E_mag"] / 1000.0, levels=22, cmap="magma")
    ax.set_title(r"Diagnostics: electric field $|\mathbf{E}|$ (kV/m)", fontsize=10.5, fontweight="bold")
    ax.set_xlabel("Radius r (m)")
    ax.set_ylabel("Height z (m)")
    fig.colorbar(im0, ax=ax, shrink=0.86)

    # 2. Axial magnetic field B_z(z) (nT)
    ax = axes[1]
    ax.plot(np.abs(em["B_z_axis_t"]) * 1e9, z_1d, color="#264653", lw=2.5)
    ax.set_title(r"Magnetic anomaly estimate $|B_z(0, z)|$ (nT)", fontsize=10.5, fontweight="bold")
    ax.set_xlabel("Magnetic flux density (nT)")
    ax.set_ylabel("Height z (m)")
    ax.grid(alpha=0.3)

    # 3. Empirical similarity scorecard
    ax = axes[2]
    names = [c["metric"].replace(" (base profile)", "").replace(" (mid/upper part)", "") for c in scorecard["checks"]]
    scores = [c["score_pct"] for c in scorecard["checks"]]
    colors = ["#2A9D8F" if s >= 80 else ("#F4A261" if s >= 40 else "#E63946") for s in scores]
    y_pos = np.arange(len(names))
    ax.barh(y_pos, scores, color=colors, height=0.62)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(names, fontsize=7.8)
    ax.set_xlim(0, 112)
    ax.invert_yaxis()
    for i, s in enumerate(scores):
        ax.text(s + 1.5, i, f"{s:.0f}%", va="center", fontsize=8, fontweight="bold")
    ax.set_title(f"Agreement with empirical ranges (mean score {scorecard['overall_similarity_pct']:.1f}%)", fontsize=10.5, fontweight="bold")
    ax.set_xlabel("In-range score (%)")
    ax.grid(axis="x", alpha=0.3)

    fig.suptitle(
        "Passive EM diagnostics of the dust cloud and the empirical tornado scorecard",
        fontsize=11.8, fontweight="bold", y=0.99,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    cfg = ControlVector(cone_mode="smooth_tanh", cyl_enabled=True, pierce_enabled=True)
    si = evaluate_si_conical_master(cfg)
    dcfg = DebrisLiftConfig()
    deb = compute_rivet_lift_profiles(si["r_1d"], si["z_1d"], cfg, dcfg)
    em = compute_em_diagnostics(
        si["r_1d"], si["z_1d"], si["u_theta_total"], deb["c_dust"],
        si["cone"]["dp_dr_analytic"], rho_s=cfg.rho_s, em_cfg=EMConfig(),
    )

    hcfg_a = HyperbolaConfig(strain_rate_s1=0.014, angle_deg=15.0, crosswind_drift_x_ms=1.5, z_top_m=cfg.z_top_m, R_pierce_m=cfg.R_pierce_m)
    s3d = assemble_full_3d_state(cfg, hcfg_a, nx=8, ny=8, nz=6)

    scorecard = evaluate_empirical_scorecard(si["metrics"], deb["metrics"], s3d["summary"], z_trans_m=cfg.z_trans_m)
    plot_em_and_scorecard(si["r_1d"], si["z_1d"], em, scorecard, RESULTS_DIR / "10_em_diagnostics_and_scorecard.png")

    protocol = {
        "em_diagnostics": em["metrics"],
        "empirical_scorecard": scorecard,
    }
    (RESULTS_DIR / "em_scorecard_protocol.json").write_text(
        json.dumps(protocol, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    print("=== DONE: em_scorecard_protocol.json ===")
    print(f"Max electric field |E|:  {em['metrics']['E_max_kv_per_m']:.2f} kV/m")
    print(f"Max magnetic |B_z|:      {em['metrics']['B_z_axis_max_nt']:.3f} nT")
    print(f"F_elec / F_pressure:     {em['metrics']['elec_to_pressure_ratio']:.3e} (diagnostic layer)")
    print(f"F_mag  / F_pressure:     {em['metrics']['mag_to_pressure_ratio']:.3e}")
    print(f"Empirical scorecard:     {scorecard['overall_similarity_pct']:.1f}%")


if __name__ == "__main__":
    main()
